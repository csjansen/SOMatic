// getGO: finds the GO terms that are enriched on each unit.
// Copyright (C) 2015 Camden Sinclair Jansen. GPL-3.0-or-later.
#include <algorithm>
#include <cctype>
#include <iostream>
#include <map>
#include <unordered_map>
#include <unordered_set>

#include "../somatic/args.hpp"
#include "../somatic/fisher.hpp"
#include "../somatic/unit_files.hpp"

using namespace somatic;

static const char* kUsage =
    "Usage: ./getGO [options] -Rows <Number of rows in your SOM> -Cols <Number of cols in your SOM>"
    " -GenePrefix <Prefix of files with genes> -Gene2GO <Gene2GO File> -GeneInfo <Gene Info File>"
    " -GOFile <GO obo File> -OutputPrefix <Output File Prefix>\n"
    "The genes must be Ensembl IDs. See README.txt for the file formats.\n"
    "Options: <default>\n"
    "-OutputTotals: File for the number of genes and GO terms on each unit.\n";

namespace {

constexpr size_t kFewestGenes = 11, kMostGenes = 1999;  // terms outside this range say little
constexpr double kAlpha = .05;

struct Ontology {
    std::unordered_map<std::string, std::string> names;
    std::unordered_map<std::string, std::vector<std::string>> parents;
};

Ontology readOntology(const std::string& path) {
    Ontology ontology;
    std::string id, name;
    std::vector<std::string> parents;
    bool obsolete = false;
    const auto finish = [&] {
        if (!id.empty()) ontology.names[id] = name;
        if (!id.empty() && !obsolete) ontology.parents[id] = parents;
        id.clear(), name.clear(), parents.clear();
        obsolete = false;
    };
    LineReader reader(path);
    for (std::string line; reader.next(line);) {
        if (line.empty()) finish();
        else if (line.rfind("id: ", 0) == 0) id = split(line, ' ')[1];
        else if (line.rfind("name: ", 0) == 0) name = line.substr(6);
        else if (line.rfind("is_a: ", 0) == 0) parents.push_back(split(line, ' ')[1]);
        else if (line.rfind("is_obsolete: true", 0) == 0) obsolete = true;
    }
    finish();
    return ontology;
}

struct Genes {
    std::string species;
    std::vector<std::string> ensembl;                      // every gene, as listed
    std::unordered_map<std::string, std::string> geneIds;  // Ensembl ID -> NCBI gene ID
};

Genes readGenes(const std::string& path) {
    Genes genes;
    LineReader reader(path);
    for (std::string line; reader.next(line);) {
        if (line.empty() || line[0] == '#') continue;
        const auto fields = split(line, '\t');
        if (fields.size() < 6) continue;
        if (genes.species.empty()) genes.species = fields[0];
        for (const auto& reference : split(fields[5], '|')) {
            const auto parts = split(reference, ':');
            if (parts.size() < 2 || parts[0][0] != 'E') continue;
            genes.geneIds[parts[1]] = fields[1];
            genes.ensembl.push_back(parts[1]);
            break;
        }
    }
    return genes;
}

using TermsOfGene = std::unordered_map<std::string, std::vector<std::string>>;

// Each NCBI gene ID's terms with everything above them in the ontology.
TermsOfGene readTerms(const std::string& path, const std::string& species, const Ontology& ontology) {
    TermsOfGene terms;
    std::unordered_map<std::string, std::unordered_set<std::string>> known;
    LineReader reader(path);
    for (std::string line; reader.next(line);) {
        if (line.empty() || line[0] == '#') continue;
        const auto fields = split(line, '\t');
        if (fields.size() < 3 || (!species.empty() && fields[0] != species)) continue;
        std::vector<std::string> toAdd{fields[2]};
        while (!toAdd.empty()) {
            const std::string term = toAdd.back();
            toAdd.pop_back();
            if (!known[fields[1]].insert(term).second) continue;
            terms[fields[1]].push_back(term);
            const auto parents = ontology.parents.find(term);
            if (parents != ontology.parents.end()) toAdd.insert(toAdd.end(), parents->second.begin(), parents->second.end());
        }
    }
    return terms;
}

struct Enrichment {
    std::string term;
    double p;
    int hits;
};

// The unit's genes without version numbers or repeats.
std::vector<std::string> uniqueGenes(const std::vector<std::string>& names) {
    std::vector<std::string> genes;
    std::unordered_set<std::string> seen;
    for (const auto& name : names) {
        const std::string gene = name.substr(0, name.find('.'));
        if (seen.insert(gene).second) genes.push_back(gene);
    }
    return genes;
}

}  // namespace

int main(int argc, char** argv) {
    return runTool(argc, kUsage, [&] {
        // -Sanity is still accepted, but has had no effect since 2018.
        const Args args(argc, argv,
                        {"-Rows", "-Cols", "-GenePrefix", "-Gene2GO", "-GeneInfo", "-GOFile", "-OutputPrefix", "-Sanity", "-OutputTotals"});
        const int rows = args.requiredPositive("-Rows"), cols = args.requiredPositive("-Cols");
        const std::string prefix = args.required("-OutputPrefix");

        const Ontology ontology = readOntology(args.required("-GOFile"));
        const Genes genes = readGenes(args.required("-GeneInfo"));
        const TermsOfGene termsOfGene = readTerms(args.required("-Gene2GO"), genes.species, ontology);
        std::cout << "GO terms: " << ontology.parents.size() << "\nGenes: " << genes.ensembl.size() << std::endl;
        if (genes.ensembl.empty()) throw Error("The gene info file has no genes with an Ensembl ID");

        const auto termsOf = [&](const std::string& ensembl) -> const std::vector<std::string>* {
            const auto id = genes.geneIds.find(ensembl);
            if (id == genes.geneIds.end()) return nullptr;
            const auto terms = termsOfGene.find(id->second);
            return terms == termsOfGene.end() ? nullptr : &terms->second;
        };
        std::unordered_map<std::string, size_t> genesWithTerm;
        for (const auto& gene : genes.ensembl)
            if (const auto* terms = termsOf(gene))
                for (const auto& term : *terms) ++genesWithTerm[term];

        std::map<std::string, std::vector<int>> mapOfTerm;  // 1 for each unit where a term is enriched
        std::vector<std::pair<size_t, size_t>> totals;       // genes and terms on each unit
        size_t recognised = 0;
        for (int unit = 0; unit < rows * cols; ++unit) {
            const auto onUnit = uniqueGenes(readUnitNames(unitPath(args.required("-GenePrefix"), unit / cols, unit % cols)));
            std::vector<Enrichment> found;
            std::unordered_map<std::string, size_t> position;
            for (std::string gene : onUnit) {
                std::transform(gene.begin(), gene.end(), gene.begin(), [](unsigned char c) { return std::toupper(c); });
                const auto* terms = termsOf(gene);
                recognised += genes.geneIds.count(gene);
                if (!terms) continue;
                for (const auto& term : *terms) {
                    if (genesWithTerm[term] < kFewestGenes || genesWithTerm[term] > kMostGenes) continue;
                    const auto [entry, isNew] = position.emplace(term, found.size());
                    if (isNew) found.push_back({term, 1, 0});
                    ++found[entry->second].hits;
                }
            }
            const int drawn = int(onUnit.size()), all = int(genes.ensembl.size());
            for (auto& entry : found)
                entry.p = hypergeometricUpperTail(entry.hits, drawn, entry.hits + int(genesWithTerm[entry.term]), drawn + all);
            std::stable_sort(found.begin(), found.end(), [](auto& a, auto& b) { return a.p < b.p; });

            // Holm's correction for testing many terms.
            auto file = openForWriting(unitPath(prefix, unit / cols, unit % cols));
            size_t kept = 0;
            for (; kept < found.size() && found[kept].p <= kAlpha / double(found.size() + 1 - kept); ++kept) {
                const auto& [term, p, hits] = found[kept];
                const auto name = ontology.names.find(term);
                file << term << '\t' << (name == ontology.names.end() ? "" : name->second) << '\t' << p << '\t' << hits << '\t'
                     << drawn - hits << '\t' << genesWithTerm[term] << '\t' << all - int(genesWithTerm[term]) << '\n';
                auto& map = mapOfTerm[term];
                map.resize(rows * cols);
                map[unit] = 1;
            }
            totals.emplace_back(onUnit.size(), kept);
        }
        if (recognised == 0) std::cerr << "Warning: none of the genes are Ensembl IDs from the gene info file, so no terms were found\n";

        auto list = openForWriting(prefix + "_List");
        std::vector<std::pair<std::string, int>> byTotal;
        for (const auto& [term, map] : mapOfTerm) {
            auto file = openForWriting(prefix + '_' + term + ".map");
            for (int unit = 0; unit < rows * cols; ++unit) file << map[unit] << (unit % cols == cols - 1 ? '\n' : '\t');
            const int total = int(std::count(map.begin(), map.end(), 1));
            const auto name = ontology.names.find(term);
            list << term << '\t' << total << '\t' << (name == ontology.names.end() ? "" : name->second) << '\n';
            byTotal.emplace_back(term, total);
        }
        std::stable_sort(byTotal.begin(), byTotal.end(), [](auto& a, auto& b) { return a.second > b.second; });
        auto totalsList = openForWriting(prefix + "_List_Totals");
        for (const auto& [term, total] : byTotal) totalsList << term << '\t' << total << '\n';
        if (args.has("-OutputTotals")) {
            auto file = openForWriting(args.required("-OutputTotals"));
            for (int unit = 0; unit < rows * cols; ++unit)
                file << unit / cols << '\t' << unit % cols << '\t' << totals[unit].first << '\t' << totals[unit].second << '\n';
        }
    });
}
