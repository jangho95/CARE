# Timing the open-route check (Table S24)

This is an English account of the design fixed on 15 December 2026 before collection of the three timed runs. The earlier component comparison and an input screen were already available. The historical ledgers route_freeze.sha256 and route_measurements.sha256 retain their original relative paths, including hashes of the Korean-language protocol and development binaries. To verify the distributed files, use the top-level SHA256SUMS. The additional repeats in S10 and the node-limit study in S11 are separate.

## Comparison and order

The main comparison moves the same exact route test from complete assignments (C) to tentative branches (B). Both variants count candidates using singleton and pair filters. They apply the same tie-breaking rule. A rejected assignment returns to the same search. There are no added cuts or restarts. C tests nonempty subsets in agent order. A is the original CARE code and additionally tests costs while counting candidates. The A versus B comparison therefore includes changes in target order, detection of empty domains, cache reuse and test costs.

The 782 practical instances retain their original order. Seed 20261215 assigns the six permutations to 130 or 131 cases each on the first pass. Rotating those orders on successive passes places each variant in each position once per input. All 7,038 measurements contribute, with no early stopping or replacement by outcome.

## Resource and verification rules

A single thread runs on CPU 0 with no competing benchmark. Each case and arm has a fresh cache. The one-second timer starts after distance preparation and includes witness validation. A late return, a stop at five million nodes or a requested check of more than 20 targets is undecided. C does not check this size limit before it requests an exact test. A separate grid BFS verifies witnesses outside the timer.

Controls include the 96 small cases, 360-window regression, subset sizes 20 and 21, late returns, node limits and backtracking after a rejected first leaf. Where A and the original solver both finish, compare the decision, node count, calls, cache statistics and maximum subset size.

## Analysis

Count resolved questions (certificates and verified relaxed witnesses) out of 782. Compare the paired outcomes and net differences within each run, then take the median across the three runs on the same inputs. Report stopping reasons separately. The 95th percentile uses rank ceil(0.95 n). Stratify by ceil(W/N) and the candidate-domain quartiles from main Table 9, with ties in the lower interval.

For each agent, connect two individually reachable targets when a shortest open path through both fits the threshold. An agent can trigger a 21-target call only if the graph has a clique of size 21. The input screen rules out such a call on 687 instances, including 65 of the 113 cases at load four or higher. Analyze these subsets separately.
