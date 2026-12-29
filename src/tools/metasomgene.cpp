// metasomgene: lists the genes or regions in each metacluster.
// Copyright (C) 2015 Camden Sinclair Jansen. GPL-3.0-or-later.
#include <iostream>

#include "../somatic/args.hpp"
#include "../somatic/unit_files.hpp"

using namespace somatic;

static const char* kUsage =
    "Usage: ./metasomgene [options] -UnitPrefix <Unit files location> -MetaclusterFile <Metacluster File Location>"
    " -OutPrefix <Output folder>\n"
    "Options: <default>\n"
    "-Metaclusters: Number of metaclusters. <20>\n";

int main(int argc, char** argv) {
    return runTool(argc, kUsage, [&] {
        // -Rows and -Cols are still accepted, but the metacluster file says which units there are.
        const Args args(argc, argv, {"-UnitPrefix", "-MetaclusterFile", "-OutPrefix", "-Metaclusters", "-Rows", "-Cols"});
        const int clusters = args.positive("-Metaclusters", 20);
        std::vector<std::vector<std::pair<int, int>>> units(clusters);
        LineReader reader(args.required("-MetaclusterFile"));
        for (std::string line; reader.next(line);) {
            if (line.empty() || line[0] == '#') continue;
            const auto fields = splitView(line, '\t');
            if (fields.size() < 3) throw Error("The metacluster file needs a row, a column and a cluster on each line");
            const auto cluster = parseInteger(fields[2], "a metacluster");
            if (cluster < 0 || cluster >= clusters) throw Error("The file has more metaclusters than -Metaclusters");
            units[cluster].emplace_back(parseInteger(fields[0], "a row"), parseInteger(fields[1], "a column"));
        }
        for (int cluster = 0; cluster < clusters; ++cluster) {
            auto file = openForWriting(args.required("-OutPrefix") + "/Genes_" + std::to_string(cluster));
            size_t count = 0;
            for (const auto& [row, col] : units[cluster])
                for (const auto& name : readUnitNames(unitPath(args.required("-UnitPrefix"), row, col))) {
                    file << name << '\t' << row << '\t' << col << '\n';
                    ++count;
                }
            std::cout << cluster << '\t' << count << std::endl;
        }
    });
}
