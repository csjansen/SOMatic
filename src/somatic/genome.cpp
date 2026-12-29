#include "genome.hpp"

#include "text.hpp"

namespace somatic {

bool parseRegion(const std::string& text, Region& region) {
    const auto parts = splitView(text, ':');
    if (parts.size() < 2) return false;
    auto ends = splitView(parts[1], '-');
    if (ends.size() < 2) {
        if (parts.size() < 3) return false;
        ends = {parts[1], parts[2]};
    }
    region.chrom = std::string(parts[0]);
    region.start = int(parseInteger(ends[0], "the start of " + text));
    region.stop = int(parseInteger(ends[1], "the end of " + text));
    return true;
}

std::string formatRegion(const Region& region) {
    return region.chrom + ':' + std::to_string(region.start) + '-' + std::to_string(region.stop);
}

void addExon(StartSite& site, const std::string& chrom, const std::string& strand, int start, int stop) {
    site.chrom = chrom;
    if (strand == "+") {
        if (start < site.position || site.position == 0) site.position = start;
    } else {
        if (stop > site.position || site.position == 0) site.position = stop;
    }
}

std::string gtfAttribute(std::string_view attributes, std::string_view name) {
    for (std::string_view entry : splitView(attributes, ';')) {
        while (!entry.empty() && entry.front() == ' ') entry.remove_prefix(1);
        const size_t space = entry.find(' ');
        if (space == std::string_view::npos || entry.substr(0, space) != name) continue;
        entry.remove_prefix(space + 1);
        if (entry.size() >= 2 && entry.front() == '"') entry = entry.substr(1, entry.find('"', 1) - 1);
        return std::string(entry);
    }
    return "";
}

StartSiteIndex::StartSiteIndex(const StartSites& sites) {
    for (const auto& [gene, site] : sites) positions_[site.chrom].push_back(site.position);
    for (auto& [chrom, positions] : positions_) std::sort(positions.begin(), positions.end());
}

int StartSiteIndex::distanceBelow(const StartSite& site, int limit) const {
    const auto& positions = positions_.at(site.chrom);
    const auto here = std::lower_bound(positions.begin(), positions.end(), site.position);
    return here == positions.begin() ? limit : std::min(limit, site.position - *(here - 1));
}

int StartSiteIndex::distanceAbove(const StartSite& site, int limit) const {
    const auto& positions = positions_.at(site.chrom);
    const auto next = std::upper_bound(positions.begin(), positions.end(), site.position);
    return next == positions.end() ? limit : std::min(limit, *next - site.position);
}

// The original did these sums in float, which moves a boundary by up to 8 bases
// past position 16,777,216. That is kept, so that results stay the same.
Region StartSiteIndex::halfwayToNext(const StartSite& site, int farthest, int reach) const {
    const int below = distanceBelow(site, farthest), above = distanceAbove(site, farthest);
    return {site.chrom, int(site.position - (below != farthest ? float(below) / 2 : float(reach))),
            int(site.position + (above != farthest ? float(above) / 2 : float(reach)))};
}

Region StartSiteIndex::upToNext(const StartSite& site, int reach) const {
    return {site.chrom, std::max(0, site.position - distanceBelow(site, reach)), site.position + distanceAbove(site, reach)};
}

void RegionIndex::add(const Region& region, int id) {
    auto& chrom = chroms_[region.chrom];
    const long long low = std::min(region.start, region.stop), high = std::max(region.start, region.stop);
    chrom.entries.push_back({low, high, id});
    chrom.longest = std::max(chrom.longest, high - low);
}

void RegionIndex::finish() {
    for (auto& [name, chrom] : chroms_)
        std::sort(chrom.entries.begin(), chrom.entries.end(), [](const Entry& a, const Entry& b) { return a.start < b.start; });
}

}  // namespace somatic
