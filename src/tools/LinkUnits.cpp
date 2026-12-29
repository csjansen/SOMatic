// LinkUnits: links the units of two SOMs that share genes, or whose regions
// lie near each other's genes.
// Copyright (C) 2015 Camden Sinclair Jansen. GPL-3.0-or-later.
#include <algorithm>
#include <iostream>
#include <tuple>

#include "../somatic/args.hpp"
#include "../somatic/genome.hpp"
#include "../somatic/unit_files.hpp"

using namespace somatic;

static const char* kUsage =
    "Usage: ./LinkUnits [options] -UnitPrefix1 <Prefix of Unit Files from First SOM> -Row1 <Rows from First SOM>"
    " -Col1 <Cols from First SOM> -UnitPrefix2 <Prefix of Unit Files from Second SOM> -Row2 <Rows from Second SOM>"
    " -Col2 <Cols from Second SOM> -Output <Output File Location>\n"
    "Options: <default>\n"
    "-Type: What the two SOMs hold, in order. [ATACxRNA,RNAxRNA] <ATACxRNA>\n"
    "-RNAUnitNameChange: Extra text at the end of the second SOM's unit file names.\n"
    "ATACxRNA options:\n"
    "-GTFFile: GTF File for your organism.\n"
    "-GeneIDType: Type of gene ID in RNA SOM unit files. [gene_id,gene_name] <gene_id>\n"
    "-Algorithm: Which GREAT algorithm is used. [OneClosest,TwoClosest,ChIPEnrich] <OneClosest>\n"
    "-SearchRange: The distance from a gene to use for GREAT. <1000000>\n"
    "-ChIPEnrichFile: Tab file from ATAC peaks, for ChIPEnrich.\n"
    "-AddChr: Put chr before the chromosome names in the GTF file.\n"
    "-Xeno: The gene file is a GFF file with ID= and Name=.\n";

namespace {

using Units = std::vector<std::vector<std::string>>;

// A link from item `a` of a unit in the first SOM to item `b` of `unit` in the second.
struct Link {
    int unit, a, b;
    std::string gene, region;

    bool operator<(const Link& other) const { return std::tie(unit, a, b) < std::tie(other.unit, other.a, other.b); }
};

struct Grid {
    int rows, cols;
    int units() const { return rows * cols; }
};

StartSites readGenes(const std::string& path, const std::string& idType, bool xeno) {
    StartSites sites;
    LineReader reader(path);
    for (std::string line; reader.next(line);) {
        if (line.empty() || line[0] == '#') continue;
        const auto fields = split(line, '\t');
        if (fields.size() < 9 || fields[2] != (xeno ? "gene" : "exon")) continue;
        const int start = int(parseInteger(fields[3], "a gene's start")), stop = int(parseInteger(fields[4], "a gene's end"));
        if (xeno) {
            const auto attributes = splitView(fields[8], ';');
            if (attributes.size() < 2) continue;
            const auto id = split(attributes[0], '='), name = split(attributes[1], '=');
            if (id.size() < 2 || name.size() < 2) continue;
            sites[id[1] + '-' + name[1]] = {fields[0], fields[6] == "+" ? start : stop};
            continue;
        }
        // Other transcripts of a coding gene say little about where it starts.
        if (gtfAttribute(fields[8], "gene_type") == "protein_coding" &&
            gtfAttribute(fields[8], "transcript_type") != "protein_coding")
            continue;
        std::string gene = gtfAttribute(fields[8], idType);
        if (idType == "gene_id") gene = gene.substr(0, gene.find('.'));  // drop the version
        addExon(sites[gene], fields[0], fields[6], start, stop);
    }
    return sites;
}

// The regions that ChIP-Enrich gives to each gene.
std::map<std::string, std::vector<Region>> readChipEnrich(const std::string& path) {
    std::map<std::string, std::vector<Region>> regions;
    LineReader reader(path);
    std::string line;
    reader.next(line);  // the header
    while (reader.next(line)) {
        const auto fields = split(line, '\t');
        if (fields.size() < 12) continue;
        const Region region{fields[1], int(parseInteger(fields[2], "a peak's start")) - 1,
                            int(parseInteger(fields[3], "a peak's end"))};
        for (const auto& gene : {fields[5], fields[11]}) {
            auto& known = regions[gene];
            const auto same = [&](const Region& r) { return formatRegion(r) == formatRegion(region); };
            if (std::none_of(known.begin(), known.end(), same)) known.push_back(region);
        }
    }
    return regions;
}

void writeLinks(std::ostream& file, std::vector<Link>& links, const Grid& second) {
    std::sort(links.begin(), links.end());
    for (size_t begin = 0, end; begin < links.size(); begin = end) {
        for (end = begin; end < links.size() && links[end].unit == links[begin].unit;) ++end;
        file << '\t' << links[begin].unit / second.cols << '\t' << links[begin].unit % second.cols << '\t' << end - begin;
        for (size_t i = begin; i < end; ++i) file << '\t' << links[i].gene << '\t' << links[i].region;
    }
}

void linkSharedGenes(std::ostream& file, const Units& units1, const Grid& first, const Units& units2, const Grid& second) {
    std::unordered_map<std::string, std::vector<std::pair<int, int>>> places;  // gene -> unit, position
    for (int unit = 0; unit < second.units(); ++unit)
        for (size_t b = 0; b < units2[unit].size(); ++b) places[units2[unit][b]].emplace_back(unit, int(b));
    for (int unit = 0; unit < first.units(); ++unit) {
        std::vector<Link> links;
        for (size_t a = 0; a < units1[unit].size(); ++a) {
            const std::string& gene = units1[unit][a];
            const auto found = places.find(gene);
            if (found == places.end()) continue;
            for (const auto& [otherUnit, b] : found->second) links.push_back({otherUnit, int(a), b, gene, gene});
        }
        file << unit / first.cols << '\t' << unit % first.cols;
        writeLinks(file, links, second);
        file << '\n';
    }
}

void linkRegionsToGenes(std::ostream& file, const Args& args, const Units& units1, const Grid& first, const Units& units2,
                        const Grid& second) {
    const std::string algorithm = args.text("-Algorithm", "OneClosest");
    const std::string idType = args.text("-GeneIDType", "gene_id");
    if (algorithm != "OneClosest" && algorithm != "TwoClosest" && algorithm != "ChIPEnrich")
        throw Error("-Algorithm must be OneClosest, TwoClosest or ChIPEnrich");
    if (idType != "gene_id" && idType != "gene_name") throw Error("-GeneIDType must be gene_id or gene_name");
    const int range = args.positive("-SearchRange", 1000000);

    StartSites sites;
    std::map<std::string, std::vector<Region>> chipEnrich;
    if (algorithm == "ChIPEnrich") chipEnrich = readChipEnrich(args.required("-ChIPEnrichFile"));
    else sites = readGenes(args.required("-GTFFile"), idType, args.has("-Xeno"));
    std::cout << "GTF Genes: " << sites.size() << std::endl;
    const StartSiteIndex index(sites);

    // The surroundings of every gene in the second SOM.
    struct Near {
        int unit, position;
        std::string gene;
        Region region;
    };
    std::vector<Near> surroundings;
    size_t missing = 0;
    for (int unit = 0; unit < second.units(); ++unit) {
        int position = 0;
        for (const auto& gene : units2[unit]) {
            std::vector<Region> regions;
            if (algorithm == "ChIPEnrich") {
                const auto found = chipEnrich.find(gene);
                if (found != chipEnrich.end()) regions = found->second;
            } else if (const auto found = sites.find(gene); found != sites.end()) {
                regions = {algorithm == "OneClosest" ? index.halfwayToNext(found->second, 2 * range, range)
                                                     : index.upToNext(found->second, range)};
            }
            if (regions.empty()) ++missing;
            for (Region& region : regions) {
                if (args.has("-AddChr") && region.chrom[0] != 'c') region.chrom = "chr" + region.chrom;
                surroundings.push_back({unit, position++, gene, region});
            }
        }
    }
    if (missing) std::cout << missing << " genes on the second SOM are not in the gene file and were skipped" << std::endl;
    RegionIndex near;
    for (size_t i = 0; i < surroundings.size(); ++i) near.add(surroundings[i].region, int(i));
    near.finish();

    for (int unit = 0; unit < first.units(); ++unit) {
        std::vector<Link> links;
        int a = 0;
        for (const auto& name : units1[unit]) {
            Region peak;
            if (!parseRegion(name, peak)) continue;
            near.overlapping(peak, [&](int i) {
                const Near& gene = surroundings[i];
                // The peak has to start inside the gene's surroundings or cover
                // them. One that only reaches in from below goes to the gene
                // below it, whose surroundings end there.
                const bool startsInside = peak.start >= gene.region.start && peak.start <= gene.region.stop;
                const bool covers = peak.start <= gene.region.start && peak.stop >= gene.region.stop;
                if (startsInside || covers) links.push_back({gene.unit, a, gene.position, gene.gene, formatRegion(peak)});
            });
            ++a;
        }
        file << unit / first.cols << '\t' << unit % first.cols;
        writeLinks(file, links, second);
        file << '\t' << links.size() << '\t' << links.size() << '\n';
    }
}

}  // namespace

int main(int argc, char** argv) {
    return runTool(argc, kUsage, [&] {
        const Args args(argc, argv,
                        {"-UnitPrefix1", "-Row1", "-Col1", "-UnitPrefix2", "-Row2", "-Col2", "-Output", "-Type", "-Algorithm",
                         "-ChIPEnrichFile", "-GTFFile", "-GeneIDType", "-SearchRange", "-RNAUnitNameChange"},
                        {"-AddChr", "-Xeno", "-Underscore"});
        const std::string type = args.text("-Type", "ATACxRNA");
        if (type != "ATACxRNA" && type != "RNAxRNA") throw Error("-Type must be ATACxRNA or RNAxRNA");
        const Grid first{args.requiredPositive("-Row1"), args.requiredPositive("-Col1")};
        const Grid second{args.requiredPositive("-Row2"), args.requiredPositive("-Col2")};
        const Units units1 = readAllUnits(args.required("-UnitPrefix1"), first.rows, first.cols);
        const Units units2 = readAllUnits(args.required("-UnitPrefix2"), second.rows, second.cols, args.text("-RNAUnitNameChange"));
        auto file = openForWriting(args.required("-Output"));
        if (type == "RNAxRNA") linkSharedGenes(file, units1, first, units2, second);
        else linkRegionsToGenes(file, args, units1, first, units2, second);
    });
}
