// getunits: writes one file per unit that lists the rows on it.
// Copyright (C) 2015 Camden Sinclair Jansen. GPL-3.0-or-later.
#include <fstream>
#include <iostream>

#include "../somatic/args.hpp"
#include "../somatic/unit_files.hpp"

using namespace somatic;

static const char* kUsage =
    "Usage: ./getunits -Rows <Rows in your SOM> -Cols <Columns in your SOM> -ScoreFile <Score File Location>"
    " -Prefix <Output Prefix for Unit Files>\n";

int main(int argc, char** argv) {
    return runTool(argc, kUsage, [&] {
        const Args args(argc, argv, {"-Rows", "-Cols", "-ScoreFile", "-Prefix"});
        const int rows = args.requiredPositive("-Rows"), cols = args.requiredPositive("-Cols");
        const std::string prefix = args.required("-Prefix");

        std::ofstream file;
        int units = 0;
        LineReader reader(args.required("-ScoreFile"));
        for (std::string line; reader.next(line);) {
            const auto fields = splitView(line, '\t');
            if (fields.size() < 2) continue;
            if (fields[0] == "unit") {
                const std::string expected = std::to_string(units / cols) + ',' + std::to_string(units % cols);
                if (fields[1] != expected || units >= rows * cols)
                    throw Error("The score file does not fit a map of " + std::to_string(rows) + " x " + std::to_string(cols));
                file = openForWriting(unitPath(prefix, units / cols, units % cols));
                ++units;
            } else {
                if (units == 0) throw Error("The score file does not start with a unit");
                double distance = 0;
                parseNumber(fields.back(), distance);
                file << fields[1] << '\t' << distance << '\n';
            }
        }
        if (units != rows * cols) throw Error("The score file has " + std::to_string(units) + " units, not " + std::to_string(rows * cols));
        std::cout << "Wrote " << units << " unit files" << std::endl;
    });
}
