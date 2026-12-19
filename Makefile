CXX ?= g++
CXXFLAGS ?= -O2 -std=c++17 -Wall

BIN_DIR := bin
SRC_DIR := src
LACAM2_DIR := third_party/lacam2/lacam2
LACAM2_SRC := $(LACAM2_DIR)/src/graph.cpp $(LACAM2_DIR)/src/utils.cpp

.PHONY: all clean verify-hashes verify-primary reproduce-intervals unit-selftest regression-gate-360

all: $(BIN_DIR)/coverage_lacam2 $(BIN_DIR)/coverage_lacam2_rev2 $(BIN_DIR)/coverage_lacam2_phase2 $(BIN_DIR)/coverage_lacam2_phase3 $(BIN_DIR)/coverage_lacam2_phase4

$(BIN_DIR):
	mkdir -p $(BIN_DIR)

$(BIN_DIR)/coverage_lacam2: $(SRC_DIR)/coverage_lacam2.cpp $(LACAM2_SRC) | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) -I $(LACAM2_DIR)/include -o $@ $< $(LACAM2_SRC)

$(BIN_DIR)/coverage_lacam2_rev2: $(SRC_DIR)/coverage_lacam2_rev2.cpp $(LACAM2_SRC) | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) -I $(LACAM2_DIR)/include -o $@ $< $(LACAM2_SRC)

$(BIN_DIR)/coverage_lacam2_phase2: $(SRC_DIR)/coverage_lacam2_phase2.cpp $(LACAM2_SRC) | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) -I $(LACAM2_DIR)/include -o $@ $< $(LACAM2_SRC)

$(BIN_DIR)/coverage_lacam2_phase3: $(SRC_DIR)/coverage_lacam2_phase3.cpp $(LACAM2_SRC) | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) -I $(LACAM2_DIR)/include -o $@ $< $(LACAM2_SRC)

$(BIN_DIR)/coverage_lacam2_phase4: $(SRC_DIR)/coverage_lacam2_phase4.cpp $(LACAM2_SRC) | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) -I $(LACAM2_DIR)/include -o $@ $< $(LACAM2_SRC)

verify-hashes:
	sha256sum -c SHA256SUMS --quiet && echo "ALL DISTRIBUTED ARTIFACT HASHES VERIFIED"

verify-primary:
	python3 scripts/verify_primary_tables.py

reproduce-intervals:
	python3 scripts/reproduce_holdout_ci.py
	python3 scripts/reproduce_dispersion.py

unit-selftest: $(BIN_DIR)/coverage_lacam2_phase4
	./$(BIN_DIR)/coverage_lacam2_phase4 route_selftest

regression-gate-360: $(BIN_DIR)/coverage_lacam2_phase4
	mkdir -p reproduced
	./$(BIN_DIR)/coverage_lacam2_phase4 holdout_exec results/holdout/holdout_manifest.txt reproduced/care_reg360_check.csv 0 4
	python3 -c "import csv; ref={(r['map'],r['seed'],r['win']):r for r in csv.DictReader(open('results/analysis/holdout_deadline_confirmation.csv'))}; cur=list(csv.DictReader(open('reproduced/care_reg360_check.csv'))); assert len(cur)==360; dj=sum(1 for r in cur if r['judge_outcome']!=ref[(r['map'],r['seed'],r['win'])]['judge_outcome']); dl=sum(1 for r in cur if r['loop_terminal']!=ref[(r['map'],r['seed'],r['win'])]['loop_terminal']); assert dj==0 and dl==0, (dj,dl); print('360-window Holdout Regression Gate: 360/360 PASS (diff_judge=0, diff_loop=0)')"
	rm -f reproduced/care_reg360_check.csv

clean:
	rm -rf $(BIN_DIR)

.PHONY: verify-fleet
verify-fleet:
	$(MAKE) -C fleet40 verify

.PHONY: verify-decisions verify-proofs pilot-wrapper
verify-decisions:
	python3 -B decisions/summarize.py

verify-proofs:
	@set -eu; tmp=$$(mktemp -d); trap 'rm -rf "$$tmp"' EXIT; bash fleet40/proofs/src/verify.sh fleet40/proofs/data "$$tmp"

pilot-wrapper:
	mkdir -p decisions/bin
	$(CXX) -std=c++17 -O2 -I$(LACAM2_DIR)/include decisions/lacam_stage.cpp $(LACAM2_DIR)/src/*.cpp -o decisions/bin/lacam_stage

.PHONY: reproduce-figures
reproduce-figures:
	python3 -B scripts/paper_graphics/figures.py
	python3 -B decisions/figure.py reproduced/fig_budget.pdf

.PHONY: verify-followup followup-build followup-checks
verify-followup:
	python3 -B followup/reproduce.py
	python3 -B followup/original/verify_paths.py
followup-build: $(BIN_DIR)/route_checks $(BIN_DIR)/policy_study
$(BIN_DIR)/route_checks: followup/src/abc.cpp followup/src/delayed.inc followup/src/input.inc src/coverage_lacam2_phase3.cpp | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) -I. -I $(LACAM2_DIR)/include -o $@ $< $(LACAM2_SRC)
$(BIN_DIR)/policy_study: followup/src/experiment.cpp src/coverage_lacam2_phase2.cpp | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) -I. -I $(LACAM2_DIR)/include -o $@ $< $(LACAM2_SRC)
followup-checks: followup-build
	mkdir -p reproduced
	./$(BIN_DIR)/route_checks checks > reproduced/d2.csv
	cmp followup/original/d2.csv reproduced/d2.csv

.PHONY: controlled-checks controlled-build verify-controlled
verify-controlled:
	python3 -B controlled/reproduce.py
controlled-build: $(BIN_DIR)/placement $(BIN_DIR)/controlled_nodes pilot-wrapper $(BIN_DIR)/coverage_lacam2_rev2
$(BIN_DIR)/placement: controlled/src/fleet.cpp src/coverage_lacam2_phase4.cpp | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) -I. -I $(LACAM2_DIR)/include -o $@ $< $(LACAM2_SRC)
$(BIN_DIR)/controlled_nodes: controlled/src/nodes.cpp controlled/src/abc_prefix.inc followup/src/delayed.inc followup/src/input.inc src/coverage_lacam2_phase3.cpp | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) -I. -Ifollowup/src -I $(LACAM2_DIR)/include -o $@ $< $(LACAM2_SRC)
$(BIN_DIR)/pool_check: controlled/src/check_pools.cpp src/coverage_lacam2_rev2.cpp | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) -Isrc -I $(LACAM2_DIR)/include -o $@ $< $(LACAM2_SRC)
controlled-checks: controlled-build $(BIN_DIR)/pool_check
	mkdir -p reproduced
	$(BIN_DIR)/controlled_nodes checks > reproduced/controlled_d2.csv
	cmp followup/original/d2.csv reproduced/controlled_d2.csv
	$(BIN_DIR)/pool_check > reproduced/controlled_pools.csv
	cmp controlled/data/pools.csv reproduced/controlled_pools.csv
	python3 -B controlled/inputs_check.py


.PHONY: verify-integrated
verify-integrated:
	python3 -B integrated/check_trace.py | diff -u integrated/diagnostic.log -
	python3 -B integrated/cost_table.py | diff -u integrated/supp_reseeding_costs.tex -

.PHONY: reproduce-tables verify-holdout-bounds
reproduce-tables:
	python3 -B scripts/rev2_generate_paper_assets.py

verify-holdout-bounds:
	python3 -B integrated/holdout_bounds.py
