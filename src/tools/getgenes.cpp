// getgenes: finds the genes near the regions on each unit, as GREAT does.
// Copyright (C) 2015 Camden Sinclair Jansen. GPL-3.0-or-later.
#include <iostream>
#include <set>

#include "../somatic/args.hpp"
#include "../somatic/genome.hpp"
#include "../somatic/unit_files.hpp"

using namespace somatic;

static const char* kUsage =
    "Usage: ./getgenes [options] -GTFFile <Gene Annotation (GTF) File Location> -InputPrefix <Unit File Prefix>"
    " -OutputPrefix <Output File Prefix> -Rows <Number of rows in your SOM> -Cols <Number of columns in your SOM>\n"
    "Options: <default>\n"
    "-Method: How far a gene's surroundings reach. [OneClosest,TwoClosest] <TwoClosest>\n"
    "-AddToChrom: Text to put before the chromosome names in the GTF file.\n";

namespace {

constexpr int kReach = 50000;

StartSites readGenes(const std::string& path, const std::string& addToChrom) {
    StartSites sites;
    LineReader reader(path);
    for (std::string line; reader.next(line);) {
        if (line.empty() || line[0] == '#') continue;
        const auto fields = split(line, '\t');
        if (fields.size() < 9 || fields[2] != "exon") continue;
        addExon(sites[gtfAttribute(fields[8], "gene_id")], addToChrom + fields[0], fields[6], int(parseInteger(fields[3], "an exon's start")),
                int(parseInteger(fields[4], "an exon's end")));
    }
    return sites;
}

}  // namespace

int main(int argc, char** argv) {
    return runTool(argc, kUsage, [&] {
        const Args args(argc, argv, {"-GTFFile", "-InputPrefix", "-OutputPrefix", "-Rows", "-Cols", "-Method", "-AddToChrom"});
        const std::string method = args.text("-Method", "TwoClosest");
        if (method != "OneClosest" && method != "TwoClosest") throw Error("-Method must be OneClosest or TwoClosest");
        const int rows = args.requiredPositive("-Rows"), cols = args.requiredPositive("-Cols");

        const StartSites sites = readGenes(args.required("-GTFFile"), args.text("-AddToChrom"));
        std::cout << sites.size() << " Genes Loaded." << std::endl;
        const StartSiteIndex index(sites);
        RegionIndex near;
        std::vector<std::string> genes;
        for (const auto& [gene, site] : sites) {
            near.add(method == "OneClosest" ? index.halfwayToNext(site, kReach, kReach) : index.upToNext(site, kReach),
                     int(genes.size()));
            genes.push_back(gene);
        }
        near.finish();

        for (int row = 0; row < rows; ++row)
            for (int col = 0; col < cols; ++col) {
                auto file = openForWriting(unitPath(args.required("-OutputPrefix"), row, col));
                std::vector<char> listed(genes.size());
                for (const auto& name : readUnitNames(unitPath(args.required("-InputPrefix"), row, col))) {
                    Region region;
                    if (!parseRegion(name, region)) continue;
                    std::set<int> hits;
                    near.overlapping(region, [&](int gene) { hits.insert(gene); });
                    for (const int gene : hits) {
                        if (listed[gene]) continue;
                        listed[gene] = 1;
                        file << genes[gene] << '\n';
                    }
                }
            }
    });
}
