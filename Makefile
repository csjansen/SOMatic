# Builds every SOMatic program into bin/, where the scripts look for them.
#   make            build
#   make test       compare the programs with the original version
#   make clean      remove what was built

CXX ?= g++
CXXFLAGS ?= -O3
# -ffp-contract=off keeps the arithmetic, and so the results, the same on
# every processor. -fno-math-errno only lets square roots be vectorised.
FLAGS := -std=c++17 -Wall -Wextra -Wno-psabi -ffp-contract=off -fno-math-errno -pthread $(CXXFLAGS)
LIBS := -pthread
ifeq ($(shell uname),Linux)
LIBS += -ldl
endif

# folder in bin/ : program
PROGRAMS := trainThread/trainsom score/scoresom map/mapsom units/getunits \
	cluster/cluster cutree/cutree metasomThread/metasom metasomgene/metasomgene \
	genes/getgenes GO/getGO partition/partition regionCounts/regionCounts diffmap/diffmap \
	LinkUnits/LinkUnits LinkMeta/LinkMeta LinkAnalyze/LinkAnalyze

LIBRARY := $(patsubst src/%.cpp,build/%.o,$(wildcard src/somatic/*.cpp))

all: $(addprefix bin/,$(PROGRAMS))

define PROGRAM_RULE
bin/$(1): build/tools/$(notdir $(1)).o $(LIBRARY)
	@mkdir -p $$(@D)
	$$(CXX) $$(FLAGS) $$^ -o $$@ $$(LIBS) $$(LDFLAGS)
endef
$(foreach program,$(PROGRAMS),$(eval $(call PROGRAM_RULE,$(program))))

build/%.o: src/%.cpp
	@mkdir -p $(@D)
	$(CXX) $(FLAGS) -MMD -MP -c $< -o $@

test: all
	tests/run.sh

clean:
	rm -rf build
	rm -f $(addprefix bin/,$(PROGRAMS))

-include $(shell find build -name '*.d' 2>/dev/null)

.PHONY: all test clean
.SECONDARY:
