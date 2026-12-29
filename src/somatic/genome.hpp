// Genes, regions and which of them overlap.
// Copyright (C) 2015 Camden Sinclair Jansen. GPL-3.0-or-later.
#pragma once

#include <algorithm>
#include <map>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace somatic {

struct Region {
    std::string chrom;
    int start = 0, stop = 0;
};

// Reads "chr1:100-200" or "chr1:100:200". Returns false for anything else.
bool parseRegion(const std::string& text, Region& region);
std::string formatRegion(const Region& region);

// Where a gene's transcription starts.
struct StartSite {
    std::string chrom;
    int position = 0;
};
using StartSites = std::map<std::string, StartSite>;

// Moves a gene's start outward to include an exon: the lowest start on the +
// strand, the highest stop on the other.
void addExon(StartSite& site, const std::string& chrom, const std::string& strand, int start, int stop);

// The value of one attribute in a GTF line's last column, without its quotes.
std::string gtfAttribute(std::string_view attributes, std::string_view name);

// Finds the nearest other start sites on the same chromosome.
class StartSiteIndex {
public:
    explicit StartSiteIndex(const StartSites& sites);

    // The part of the genome that belongs to a gene, as GREAT defines it:
    // halfway to the genes on either side, or `reach` when there is none
    // within `farthest`.
    Region halfwayToNext(const StartSite& site, int farthest, int reach) const;
    // Up to the genes on either side, or `reach` where there is none.
    Region upToNext(const StartSite& site, int reach) const;

private:
    std::unordered_map<std::string, std::vector<int>> positions_;

    // Distance to the next site below or above, or `limit` if none is nearer.
    int distanceBelow(const StartSite& site, int limit) const;
    int distanceAbove(const StartSite& site, int limit) const;
};

// Finds the regions that share at least one base with another.
class RegionIndex {
public:
    // `id` is what overlapping() returns for this region.
    void add(const Region& region, int id);
    void finish();

    // Calls visit(id) for each region that overlaps, in no fixed order.
    template <typename Visit>
    void overlapping(const Region& region, Visit visit) const {
        const auto found = chroms_.find(region.chrom);
        if (found == chroms_.end()) return;
        const auto& chrom = found->second;
        auto entry = std::lower_bound(chrom.entries.begin(), chrom.entries.end(), region.start - chrom.longest,
                                      [](const Entry& e, long long start) { return e.start < start; });
        for (; entry != chrom.entries.end() && entry->start <= region.stop; ++entry)
            if (entry->stop >= region.start) visit(entry->id);
    }

private:
    struct Entry {
        long long start, stop;
        int id;
    };
    struct Chrom {
        std::vector<Entry> entries;
        long long longest = 0;
    };
    std::unordered_map<std::string, Chrom> chroms_;
};

}  // namespace somatic
