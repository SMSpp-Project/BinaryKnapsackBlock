# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- the arc-flow formulation of the dynamic programming recursion, chosen by
  the `f_static_constraints_Configuration` of the BlockConfig: 1 the whole
  graph, 2 its restriction to the arcs of the solutions met so far, which
  `generate_dynamic_variables()` grows with the arcs of the solution
  written in the Block and, according to the Configuration it is given,
  with the paths of the unfixed items of smallest penalty (a
  `SimpleConfiguration< double >` f), plus the arcs of reduced cost at most
  eps (a `SimpleConfiguration< std::pair< double , double > >` (f , eps)),
  possibly at most ceil( g u ) such paths for u unfixed items, or only once
  the others bring no new arc (a `SimpleConfiguration< std::vector< double >
  >` (f , eps , g , l)); the formulation describes the convex hull of the
  solutions, and needs binary items and integer weights; 3 is the natural
  formulation until `generate_dynamic_variables()` is first called, and 2
  afterwards, so that a Solver of the Block sees the natural one until the
  restricted formulation is first grown

- `get_fixing_penalties()`, by one forward and one backward pass of the
  dynamic programming recursion

- `BinaryKnapsackSolver` reads `intMaxSol` and keeps a pool of solutions,
  which `new_var_solution()` moves through: `get_var_solution()`,
  `get_Solution()`, `get_var_value()` and the bound on the side of the
  solutions then give the current one; the solutions of the last pool that
  are still feasible after the changes of the data are priced again and
  offered to the next one. `CoreDPBinaryKnapsackSolver` fills it, in the
  pure 0-1 case, with the packings that the solve meets (each incumbent
  replaced, the solution of the small core of `intLazyCore`, the previous
  solution repaired): the first is optimal, the others feasible, distinct
  and by non-increasing value, and the run is the same as with
  `intMaxSol` 1, the default

- `CoreDPBinaryKnapsackSolver` has the parameters `intUseCutOff` (default
  0): bit 0 floors the incumbent at the cutoff on the side of the bounds
  and returns `kCutOff` when no solution beats it, bit 1 stops the
  enumeration when the incumbent reaches the cutoff on the side of the
  solutions; `COMBOBinaryKnapsackSolver` and `RECORDBinaryKnapsackSolver`
  apply bit 0. And `dblDomEps`, `dblDomAcc` (default 0) and
  `intEpsDomination` (default 0), with the names and the meaning of the
  dynamic programs of `UCBlock`: an error that the solve may make, spent
  widening the cuts of the enumeration (0) or half of it in an
  eps-dominance of the merge (1); `get_ub()` - `get_lb()` reports the
  error actually made, i.e., how much the bounds cut only by the widening,
  and the states removed only by the eps-dominance, could give more. With
  all of them at their default the run is the one before, by an
  enumeration compiled without them

- `tools/install_record.sh`, which checks out the sources of RECORD (its
  `source/` directory), at the commit that the release tarball of SMS++
  carries (`--version` another one, RECORD having no release), under
  `$HOME/record` by default, or moves the checkout to that commit, in place
  of the code of `INSTALL.sh` of the umbrella, which calls it, with the
  contract of the installers of the modules of SMS++ (`--prefix`,
  `--version`, `--jobs`, `--system`, `--env-file`, exit 3 out of Linux and
  macOS); `tools/install_record.ps1` exits with 3, since on Windows RECORD
  is not used

- `DPBinaryKnapsackSolver` has the parameter `intBoundPrune` (default 0, the
  full table as before): with 1 a state of the table is not expanded when
  its label plus the Dantzig bound of the items still to be decided is
  below the best solution found so far (the greedy one first, then those
  that the bound itself finds), and each column costs as many operations as
  its states; the optimal value and the solution are those of the full
  table, and a solve restarts from the first item whatever `dblReopt` says.
  On the Pisinger classes 1-5 of 50 to 1000 items the states expanded are
  16 to 630 times fewer, on the subset-sum class 6 about 2 times

- `DPBinaryKnapsackSolver` writes in its log, if it has one, the states
  that each solve expands and those removed by the dominance and by the
  bound

- the group of the variables of `BinaryKnapsackBlock` is named
  `x_knapsack`, so that a Solver can be told about it by name, as the
  `vstrBranchGroups` of `LagrangianDualRelaxationSolver` (`x_knapsack[0]`
  being the first item of each knapsack)

- `GreedyRelaxationBinaryKnapsackSolver` bounds a node again after a
  change of the profits, of the weights and of the capacity without solving
  it [see `RelaxationSolver::shifted_bound()`]: its certificate is the
  multiplier of the capacity (the efficiency of the critical item) and the
  Lagrangian value, updated exactly at that multiplier in a time linear in
  the changed items, or the excess of the capacity of an empty node

### Changed

- a `BinaryKnapsackBlockMod` of a change of the weights, of the capacity or
  of the profits says which way the change goes when all the values move
  the same way (`BinaryKnapsackBlockMod::changes_of( int , bool , bool )`),
  the variables being binary: weights up or the capacity down only shrink
  the feasible region, weights down or the capacity up only enlarge it, and
  profits up (down) only increase (decrease) the objective, whatever the
  sense; values that move both ways say both, as before. `test` checks each
  case

- the active lock on the queue of the `Modification` is taken by the
  `FlagLock` of SMS++, which does the same, rather than by a private copy of
  it (`ModLock`)

- `tools/install_record.sh` checks out RECORD in a shell of MSYS2 too (the
  toolchains `ucrt64` and `clang64` of the umbrella), whose compilers have
  the POSIX clocks and the 128-bit integers that RECORD uses, in place of
  exiting with 3

- `tools/install_record.sh` and `.ps1` take `--toolchain` (`-Toolchain`),
  the toolchain of `toolchains.tsv` of the umbrella, as every installer of
  a module does, and refuse one of another system; `.ps1` refuses an
  argument that is none of its parameters, which it took by position

- `tools/install_record.sh` takes RECORD at the commit of its record of
  `deps.tsv` of the umbrella, in place of the commit written in it

- the Doxygen of `CoreDPBinaryKnapsackSolver` says what the Solver computes,
  with the formulas of the enumeration around the break item, of the bound
  U2, of the surrogate relaxation with a cardinality constraint and of the
  reduction of Dembo and Hammer, and with the full references of MINKNAP,
  COMBO, RECORD, U2, Dembo-Hammer and Balas-Zemel, it expands the names of the
  heuristics, and it gives the Lagrangian bound of `intReopt` 3 and says
  that the certificates of `intReopt` are our construction, and that of
  `RECORDBinaryKnapsackSolver` gives the paper of RECORD

- the Doxygen of `BinaryKnapsackBlock::static_initialization()` lists the
  methods that it registers in the methods factory, `chg_weights()`,
  `chg_profits()` and `chg_capacity()`, instead of those of `MCFBlock`

- the Doxygen of `GreedyRelaxationBinaryKnapsackSolver` says that, with
  `intIncremental` 0, `compute()` resumes the greedy fill from the first item
  that has entered or left the relaxation, instead of filling the whole
  knapsack again

- `DPBinaryKnapsackSolver` keeps its predecessors, a table of N + 1 rows of
  up to C + 1 entries that is most of its memory, as bits rather than as
  bytes: the memory is 8 times smaller from N = 10000 (24.3 GB to 2.8 GB with
  N = 30000), the time 17-20% larger

- with no Configuration, `BinaryKnapsackBlock::is_feasible()` checks the
  Constraint up to the relative violation `Block::DefaultFeasTol`, as the core
  asks, instead of 0, i.e., the exact check

- `update_instance()` of `BinaryKnapsackSolver` tells that no Modification is
  queued by an atomic flag read with no lock, and takes the lock only when
  there may be one, and `GreedyRelaxationBinaryKnapsackSolver` keeps the
  items it skips and those it complements as bytes rather than as bits: a
  move of the tree, which applies one Change per level, costs 19% fewer
  instructions with the incremental relaxation

- the makefiles give the shared library of the module by default, a DLL on
  Windows, as CMake does, and its objects with `SMSppSTATIC` [see
  `lib/makefile-shared` of SMS++]

- the library is kept in whoever links it by a source that calls its
  `SMSpp_force_load_` function, the tests and the tools take the static
  libraries whole by the `WHOLE_ARCHIVE` feature of CMake and copy the DLLs
  next to them only where there are any, and the installed run-time path is
  the one of `smspp_install_rpath()`, with no test on the system or on the
  compiler [see `SMSppModule.cmake` of SMS++]; CMake 3.24 or later is needed

- the batteries and the scripts that write the data are run by the `bash`
  that `SMSpp_BASH` finds, with the testers named by `$<TARGET_FILE>`, on
  every system

- RECORD is built where its shim compiles, with `-fopenmp-simd` where the
  compiler takes it, and COMBO where the C compiler has the 128-bit integer

- a step of `GreedyRelaxationBinaryKnapsackSolver` with `intIncremental` 1
  reads the items and the data of the Change in place, by its `num_items()`
  and `item()`, allocating only its undo, and its branching reads the cells
  of `GlobalInformation::str_LocalFixingAllowed` and
  `GlobalInformation::str_Incumbent` through a reference taken at the first
  branching that finds them, instead of looking them up at every node

- `GreedyRelaxationBinaryKnapsackSolver::apply()` and the undo of a step
  tell the Range and Subset Changes, and a GroupChange, by the address of
  their `type_info` before any `dynamic_cast`, which compares the names of
  the types as strings when the `type_info` are not merged across shared
  libraries

- the reduced-cost pegging in the branching of
  `GreedyRelaxationBinaryKnapsackSolver` looks at no item when the gap
  between the relaxation and the incumbent exceeds the largest margin of an
  item, which `BinaryKnapsackSolver::max_margin()` gives in logarithmic time
  from an envelope built with the efficiency order

- `BinaryKnapsackSolver` follows each (un)fixing of an item, and a change
  of the capacity, in the profit and the capacity left by the fixed items
  and in the membership of the item in the relaxation, so that
  `GreedyRelaxationBinaryKnapsackSolver` re-solves under new fixings with
  no pass over all the items, but one after every `n` items (un)fixed when
  the data are not integer, which bounds the rounding

- `BinaryKnapsackSolver` reads the items of a Range or a Subset (un)fixing
  Change in place, telling the two by the address of their `type_info`,
  with no virtual call for each item

- the continuous relaxation of `GreedyRelaxationBinaryKnapsackSolver` with
  `intIncremental` 0 resumes the greedy fill from the first item, in the
  efficiency order, that has entered or left the relaxation since the last
  solve, the critical item being found by a binary search on the part of
  the fill before it, and the solution is written item by item only when
  it is read

- `BinaryKnapsackSolver::set_fixing()` queues the item, and
  `follow_fixings()`, called before the solve, changes the profit and the
  capacity left by the fixed items and the membership in the relaxation of
  each queued item whose fixing differs from the one they reflect, so that
  an item (un)fixed and then put back, as a move between two nodes of a
  tree does with those of the common ancestor, costs no update

- the reduced-cost pegging of `GreedyRelaxationBinaryKnapsackSolver` looks
  only at the blocks of `BinaryKnapsackSolver::MarginBlock` consecutive
  items whose largest margin, which `max_margin()` gives for each of them
  as for all the items, reaches the gap, and reads the value of an item in
  the relaxation from its position in the efficiency order

- with `intIncremental` 1 the branching Change of the child of
  `GreedyRelaxationBinaryKnapsackSolver` that takes the critical item
  carries the state of the greedy fill once the items before it that do
  not fit with it are out, which `branch()` computes, so that applying it
  again along the tree looks at no item

- `GreedyRelaxationBinaryKnapsackSolver::apply()` tells a Range (un)fixing
  Change with no undo asked, the step of a move along a tree, before any
  other, and applies it inline, by `BinaryKnapsackSolver::fix_range()` or
  by the greedy fill, whose functions are inline, the Change of a branching
  of one item with the state of the current data being applied by
  `inc_step()` with nothing else looked at

- `BinaryKnapsackSolver::update_instance()` takes no list and makes no call
  when no Modification is queued, and `GreedyRelaxationBinaryKnapsackSolver`
  with `intIncremental` 1 reads the items of a Range or a Subset (un)fixing
  Change in place, building the undo Change only when it is asked for

### Fixed

- `tools/install_record.ps1` stops when `choco install` fails,
  in place of going on without the package

- `DPBinaryKnapsackSolver::compute()`, `CoreDPBinaryKnapsackSolver::compute()`
  and `GreedyRelaxationBinaryKnapsackSolver::compute()` `read_lock()` the
  `BinaryKnapsackBlock` by a `BlockLock` while the pending `Modification`
  re-read it (`GreedyRelaxationBinaryKnapsackSolver` for the whole call),
  unless their identity owns it already (as lent to them), and return
  `kBlockLocked` if it cannot be locked: before, only `load()` locked it;
  they also hold the mutex of the `Solver` by a `std::unique_lock`, rather
  than by `lock()` and `unlock()` by hand, which an exception in between
  skipped (say, the refusal of a weight that is not integer by
  `CoreDPBinaryKnapsackSolver`), leaving the `Solver` locked

- `COMBOBinaryKnapsackSolver` runs in several threads at once, as those of
  the components of a Block solved by a parallel Solver do: the point to
  which `src/COMBOGuard.c` makes the `exit()` of COMBO jump back was one
  for the whole program, so that an internal error of COMBO in one thread
  jumped onto the stack of another, and the variables of `combo.c` outside
  its functions and static in them were shared as well; now the first is
  `_Thread_local`, and the copy of `combo.c` that CMake and the makefile
  write declares the others so; the unit test solves its instances with
  every exact Solver in 4 threads at once

- the core enumeration of `CoreDPBinaryKnapsackSolver` with integer
  profits floors the value to beat at a multiple of their gcd before asking
  an improving solution to beat it by the gcd: a floor that was not on that
  grid, which the fixed core of `intLazyCore` can pass, cut solutions that
  beat it by less

- the active locks on the queue of the `Modification` of
  `BinaryKnapsackSolver` and `DPBinaryKnapsackSolver` are taken by a scoped
  lock, which is given back also when a `push_back()` under it throws
  (`std::bad_alloc`) in `add_Modification()` of both and in
  `process_outstanding_Modification()` of the latter, while it was left
  held and every later call spun forever; `update_instance()` no longer
  hands the lock over to `drain_Modification()`, which takes it itself

- `BinaryKnapsackSolver` and `DPBinaryKnapsackSolver` reload the
  `BinaryKnapsackBlock` after an `NBModification` at the next `compute()`
  instead of in `add_Modification()`, which read-locked the Block with the
  spin on the queue held: whoever had loaded the Block still owned it, so
  the read-lock failed, the exception left the spin held and the next
  `compute()` spun forever; a reload that throws is tried again at the next
  `compute()`, and `DPBinaryKnapsackSolver::compute()` unlocks its mutex
  when processing the Modification throws

- `DPBinaryKnapsackSolver` and `BinaryKnapsackSolver` give the read-lock
  of the `BinaryKnapsackBlock` back also when loading it throws (say, on a
  weight that is not integer), which left it locked forever (by the
  `BlockLock` of SMS++)

- `CoreDPBinaryKnapsackSolver` and `GreedyRelaxationBinaryKnapsackSolver`
  keep in view the `get_int_par()` by name, which the one by index they
  redefine hid when the class is the static type of the call;
  `BinaryKnapsackBlock` keeps in view
  `Block::load( const std::string & , char )`, which its `load()` from
  memory hid; `BinaryKnapsackSolution::print()` is const, so that it
  overrides `Solution::print()` and `operator<<` prints the values of the
  variables instead of the address

- `BinaryKnapsackBlock::static_initialization()` registers the methods only at its first
  call, as `Block::static_initialization()` recommends, the method being
  called again for each derived class that does not redefine it

- `BinaryKnapsackBlockSbstChange` writes and reads its items as the values
  of the `Subset` variable, and reads the type and the data of the base
  class too, so that a Change written to netCDF is read back the same;
  before, the bytes of the vector object were written and only the items
  read

- `apply()` of `BinaryKnapsackBlockSbstChange` and of
  `BinaryKnapsackBlockRngdChange` passes its `ModParam` to the fixings and
  the unfixings as to the other changes, so that a fixing or an unfixing
  with `eNoMod` issues no `Modification`; the fixing of a `Subset` took
  them as its `ordered`, and the unfixings did not pass them

- `GreedyRelaxationBinaryKnapsackSolver` with `intIncremental` 1 gives
  the same relaxation when `compute()` is called again with no `Change`
  in between, as a branch-and-bound that evaluates a node twice does; when
  every free item fitted, the second call added them to the fill again

- the branching of `GreedyRelaxationBinaryKnapsackSolver` with
  `intIncremental` 0 pegs the items by their reduced costs, reading
  the incumbent from `GlobalInformation::str_Incumbent` and only while
  `GlobalInformation::str_LocalFixingAllowed` holds, instead of from a
  Collection that nobody declares

- the makefile passes the directory of the header of RECORD as a word of its
  own after `-isystem`, which MSYS2 turns into a path of Windows for its
  compilers.

- the shim of RECORD is included as a system header, so that the warnings of
  RECORD are not shown as those of the module

- `DPBinaryKnapsackSolver` restarts from the first item whenever the
  residual capacity, i.e., the capacity minus the weights of the items
  fixed or preprocessed to 1, is larger than the one of the stored labels,
  so that a restart gives the result of a solve from scratch in every case;
  a lighter item fixed to 1 given by a `Subset` made the capacity grow and
  the restart lose the solutions with the items preprocessed before as too
  heavy, while a lighter item given by a `Range` restarted from the first
  item even when nothing grew

- `DPBinaryKnapsackSolver` names `dblReopt` in `dbl_par_idx2str()` and gives
  its default in `get_dflt_dbl_par()`, so that it is written in a
  `ComputeConfig` read out of the Solver and its default is not an
  exception, and the `get_dbl_par()` and `get_int_par()` by name are
  visible on the class

- `DPBinaryKnapsackSolver::is_get_Solution_physical()` returns `true`, as
  its `get_Solution()` builds the Solution out of the table and does not
  write into the `BinaryKnapsackBlock`, as `BinaryKnapsackSolver` does
- a Variable added to or removed from the `LinearFunction` of the
  Objective or of the Constraint is refused with an exception: both have one
  term per item in the order of the items, which is how their coefficients
  are translated into the data, and the removal was ignored, leaving in the
  data the profit (or the weight) of the item, which its Solver kept using

## [0.7.0] - 2026-11-16

### Added

- the tester checks what each reader of the Modification gets: a Solver
  that reads the physical ones only those, one that reads the abstract ones
  only those, and with no reader of a kind that kind is not issued

### Changed

- `BinaryKnapsackSolver::concerned_by()` and
  `DPBinaryKnapsackSolver::concerned_by()` are `eModPhys`: the abstract
  Modification of the Block, which the two Solver have no use for, no
  longer reach them

### Fixed

- `bk2nc4` uses `smspp_terminate()` of the core, with which it aborts with a
  message when `std::terminate()` is called with no exception, e.g., by the
  destructor of a `std::thread` that can still be joined, where rethrowing
  the null exception crashed

- the installed module `smspp.binaryknapsackblock` could not be imported,
  since its package gave the interface of the module the target of the
  library by its name in the build tree, which an installed package does not
  have

- `GreedyRelaxationBinaryKnapsackSolver` with `intIncremental` 1: the
  value of a branching fixing is that of the item in the Block, as for any
  Change, rather than that of the item in the fill, which is the opposite
  for a complemented item and changes with the signs of the data; under a
  `BranchAndXSolver` that retains its tree (`intReoptimize`), the state of
  the fill a branching Change carries is taken only if it is of the current
  data, the fill starting again out of the fixed items otherwise (an item
  settled by its signs included), and the child that takes the critical
  item is no longer left out when local reductions are not allowed; the
  optimum after a change of the profits, of the weights or of the capacity
  was wrong

## [0.6.0] - 2026-11-03

### Added

- the tester checks what each physical Modification says it changes
  (`changes()`) against what the change does to the model, written down in
  the tester, for every type of `BinaryKnapsackBlockMod`

- the makefiles build the C++20 module `smspp.binaryknapsackblock` when
  `SMSppMOD` is not empty (e.g., `make SMSppMOD=1`), with clang++ 16 or
  later [see `lib/makefile-mod` of SMS++]

- the C++20 module `smspp.binaryknapsackblock`
  (`src/BinaryKnapsackBlock.cppm`), which exports every name that the
  headers declare at namespace scope and re-exports `smspp`, so that a
  source file can write `import smspp.binaryknapsackblock;` in place of the
  `#include` of the headers; it is built with the CMake option
  `SMSpp_BUILD_MODULE`, as the target `SMS++::BinaryKnapsackBlock_module`

### Changed

- the README leaves the channels that distribute SMS++ to the
  installation guide of the wiki (Installing-SMS++), keeping the names
  of the packages of the module

- the Modification of the module say what they change to the constructor
  of `Modification`, since `changes()` is no longer virtual and returns
  that value, which whoever forwards them can refine with `set_changes()`

- the pipeline builds the module also with its makefiles, after CMake, and
  runs on a change of the makefiles too [see `ci/makefile` of the umbrella]

- `SMSpp_BUILD_MODULE` no longer stops the configuration when the C++20
  module cannot be built, i.e., with a CMake older than 3.28, a generator
  other than Ninja or Visual Studio, a compiler other than Clang 16 (with
  `clang-scan-deps`) or MSVC 19.34, or a module it imports that is not
  there: the option is turned off with a warning that says why, and the
  build goes on with the headers [see `cmake/CheckModule.cmake` of SMS++]

- a `BinaryKnapsackBlockChange` takes its data by moving them rather than
  copying them, the undo of a fixing on a range is a fixing on the range,
  and the second child of a branching takes the pegged items of the first
  rather than a copy, which saves an allocation per Change on each side

- the instances of `data/` are downloaded and extracted by the targets
  `download_bk_<fmt>` and `extract_bk_<fmt>`, written as in every module
  that keeps its instances in the Package Registry, and the marker of the
  extraction carries the format in its name, so that a tree extracted
  before extracts once more; `fetch_bk_data` is now `extract_bk_txt`

### Removed

- the forms of `chg_weights()`, `chg_profits()` and `chg_capacity()` taking
  an iterator, and their registration in the methods factory, which has only
  the span forms; the Change of the module, `bk2nc4` and the tester pass a
  span

### Fixed

- `BinaryKnapsackBlockSbstChange::apply()` passed its `issueMod` to
  `chg_weights()`, `chg_profits()` and `chg_integrality()` as the bool
  telling whether the Subset is ordered, and its `issueAMod` as the
  `issueMod`, so that the abstract Modification was never issued

- on Windows, the executables that copy their DLLs next to themselves
  are linked one at a time (a job pool of Ninja), since two copies of the
  same DLL into one directory collided (e.g., with the clang++ of MSYS2)

- with the compilers of MinGW (MSYS2) the target asks whoever links it
  for the symbol that forces the module in, as with MSVC and on macOS:
  the linker imports a DLL only for the symbols asked for, so that a
  program that used none had the module left out and its classes
  missing from the factory

- fixing or unfixing an item issued two `BinaryKnapsackBlockMod` instead of
  one: the abstract Modification of the fixing of the `ColVariable` came
  back to `add_Modification()`, which found the item not yet fixed and
  issued the first; `fix_x()` and `unfix_x()` now change the state of the
  item before the `ColVariable`, in all their forms

- `RECORDBinaryKnapsackSolver` builds on the current RECORD, whose
  `add_item()` numbers the items itself in the order they are added, as on
  the earlier versions, which take the id as an argument

- the makefiles of the tests and of the tools build also with g++: they
  take the option that stops at the first error and the one of the
  debugging information, which clang++ and g++ spell differently
  (`-ferror-limit=1` and `-glldb` against `-fmax-errors=1` and `-ggdb`),
  from `SMSppSWERR` and `SMSppSWDBG` of `lib/makefile-OS` of SMS++

- `is_feasible()` with the abstract representation checks the knapsack
  constraint with the static `RowConstraint::is_feasible()` of the core, as
  the other Blocks do, so that a relaxed constraint is skipped; the check
  takes a tolerance, out of the Configuration passed or else out of the
  `BlockConfig`, relative as a `SimpleConfiguration< double >` and relative
  or absolute as a `SimpleConfiguration< std::pair< double , int > >`, which
  holds for the Variable and for the physical check as well; with none the
  check is exact, as before

## [0.5.0] - 2026-10-09

### Added

- a tester of the module in `test/`, run by `ctest -L BinaryKnapsackBlock`,
  which needs nothing but the core: on small instances built in memory, whose
  optimum it finds by enumeration, every Solver of the module has to find the
  optimum (or the value of the relaxation and bounds on the two sides of the
  optimum) with a feasible Solution worth it, over the corners of the data,
  the fixings, the two senses, a sequence of changes made both on the Block
  and through its abstract representation, the netCDF round trip, the R3
  copy and the branching of the relaxation Solvers; the Solvers and their
  parameters come from the `BlockSolverConfig` files of `test/`, and the CI
  of the module builds the tester alone with the core, as a user of the
  module would

- `bk2nc4`, which writes as a netCDF file a textual instance in the
  Pisinger/Jooken benchmark format or in the native one, so that whoever
  reads a `Block` rather than a knapsack has one to read; it can reverse the
  sense while doing so, changing the sign of the profits, the problem being
  the same one, which is what a component of a decomposition of a
  minimization problem has to be. `tools/batch` writes a handful of the
  curated instances this way and the `run_bk2nc4` target drives it

- `is_sol_feasible()` reads the solution out of the `BinaryKnapsackSolution`
  and checks it against the data of the problem, i.e. the bounds and the
  integrality of the items, the ones that are fixed and the capacity, so that
  the Variable of the `BinaryKnapsackBlock` are neither needed nor touched,
  which `is_sol_feasible_physical()` says; the check that the base class does,
  writing the solution in the Variable and putting back what was there, is
  what a Function revalidating a global pool of hundreds of entries used to
  pay for each of them

- `intReopt` 5 of `CoreDPBinaryKnapsackSolver`: as 4, the certificate being
  checked on the original items rather than on the core, so that it
  survives a change of the core: an item fixed since the last solve at its
  value in the previous solution keeps it valid, an item unfixed since is
  one more item whose flip the bounds have to exclude, and the items that
  leave the core because a datum changed sign have to take there their value
  in the previous solution, as at the nodes of a branch-and-bound or along a
  Lagrangian dual whose multipliers change the sign of some profits

- `intReopt` 4 of `CoreDPBinaryKnapsackSolver`: as 3, and moreover an item
  that the Lagrangian bound does not clear is tried again with the
  Martello-Toth bound with that item flipped (the larger of the two
  continuous bounds with the critical item fixed to 0 and to 1), which sees
  that an item as large as the capacity is taken whole or not at all, as in
  the subproblems of the Lagrangian relaxation of facility location
  problems; `get_reopt_outcome()` returns 4 when it was needed

- the certificate of `CoreDPBinaryKnapsackSolver` (`intReopt` 2 and 3)
  covers the changes of the weights too: the items of the previous solution
  may gain weight while it still fits, and the other items may gain weight
  or lose it, an item losing weight being then checked by the Lagrangian
  bound as one whose profit moved

- `CoreDPBinaryKnapsackSolver` reoptimizes a sequence of solves, as chosen by
  `intReopt`: with 1 the previous optimal solution, repaired to the new data,
  is the incumbent the enumeration starts from; with 2 it is moreover
  returned with no solve at all when the changes since cannot have made it
  suboptimal (same core items, a capacity no larger that it still fits, the
  taken ones with the same weight and no less profit, the others with no
  less weight and no more profit); with 3 also when some profit moved against it, provided that for
  each such item a Lagrangian bound with that item flipped cannot beat it,
  the test being skipped for a doubling number of solves after repeated
  failures

- `CoreDPBinaryKnapsackSolver::get_reopt_outcome()` says how much of the
  previous solve the last one reused: nothing, the previous solution as the
  incumbent, or the previous solution itself, returned with no solve because
  the changes could not affect it or because a Lagrangian bound showed it

- the components of the enumeration of `CoreDPBinaryKnapsackSolver` are
  switched by int parameters instead of macros, so that the choice can be
  made per instance in a configuration file: `intSurrogate`,
  `intSurrTrigger` and `intSurrAdapt` for the surrogate relaxation with a
  cardinality constraint and its adaptive rules, `intDPExtension`,
  `intDominanceFix`, `intReductionFix`, `intPrimalHeur` and `intLazyCore`;
  all of them are exact, changing the running time and never the optimum

- `RECORDBinaryKnapsackSolver` and `COMBOBinaryKnapsackSolver` hand the
  integer core of the instance to RECORD and to COMBO, everything else
  (the mirror of the data, its reduction, the reoptimization of `intReopt`
  and the case with continuous variables) being that of
  `CoreDPBinaryKnapsackSolver`, from which they derive. They are only built,
  by CMake and by the makefiles, if the sources are found: `RECORD_ROOT` is a
  checkout of RECORD, which `INSTALL.sh` makes, and `COMBO_ROOT` the
  directory with `combo.c` and `combo.h` of its authors, which are for
  academic or non-commercial use only and are not distributed; each is
  looked for in the variable, in the environment and in the default path of
  `extlib`. The sources are used as they are, but for the `main()` of
  RECORD, which is cut away, and the products of profits and weights in
  COMBO, which are widened to 128-bit integers so that its tests stay exact
  past 2^53; the tester of the module runs them when the build has them

### Changed

- the enumeration of `CoreDPBinaryKnapsackSolver` does less work per state
  and generates fewer states: the break item is found by quickselect, the
  states carry a 64-bit mask of the last items with checkpoints from which
  the solution is rebuilt, the profits are integers whenever the data allow
  it, the core is first solved on a small window around the break item as a
  heuristic, and the items are reduced against the incumbent and fixed by
  dominance while the enumeration grows

- the data archive is downloaded by version: `DATA_VERSION` in CMakeLists.txt
  names the version of the Package Registry to read, and the archive and the
  marker of its extraction carry it in their name, so that a tree holding
  an older extraction (the cache of the CI, or a clone extracted before)
  downloads and extracts again instead of running on the old data;
  data/upload-txt publishes the archive under that version

- the makefile asks for `-O3 -DNDEBUG` and nothing else, the macro of the
  patch for `boost::any` on macOS having no reason to be there since there is
  no `boost::any` left in the core

- whoever links the module keeps it: the classes of a module register
  themselves in the factory from a static initialiser, and a linker that
  drops what looks unused takes the registration away with it, so the target
  now tells whoever links it to keep the symbol that forces the module in,
  and on ELF, where naming the symbol is not enough, the library as a whole

- `chg_weights()`, `chg_profits()` and `chg_capacity()` take their data as a
  `std::span< const double >`, whose length they check against the Range or
  the Subset instead of reading past the end, and are registered in the
  methods factory in that form too; the forms taking an iterator stay, and
  defer to the span ones

- `fix_x()` and `unfix_x()` issue their "abstract" Modification inside a
  GroupModification, one per call, rather than one loose Modification per
  item: a Solver able to execute a whole set of fixings in one operation can
  then do so, while one that is not takes the group apart and sees exactly
  what it saw before

### Removed

- `IncrementalGreedyRelaxationBinaryKnapsackSolver` as a class of its own:
  its greedy fill kept across the (un)fixing Changes, whose children carry
  the residual capacity, the profit and the position from which the search
  of the critical item resumes, and whose undo brings back the state of the
  parent, is the parameter `intIncremental` of
  `GreedyRelaxationBinaryKnapsackSolver`, chosen in the configuration

- `ParallelDPBinaryKnapsackSolver`, and with it the OpenMP the library linked:
  its parallelism over the capacities of each item made it at best 2 to 4
  times faster than `DPBinaryKnapsackSolver` with 8 threads on 10000 items
  (slower on 1000), while `CoreDPBinaryKnapsackSolver` solves the same
  instances 3 to 4 orders of magnitude faster than either

### Fixed

- the incremental greedy fill dropped the items heavier than the residual
  capacity, which the relaxation may take a fraction of; it also rounded a
  complemented or continuous critical item the wrong way, applied a Subset
  Change differently from a Range one, emptied the data of a Change it
  applied (so that applying it again did nothing), divided by 0 when sorting
  the items of weight 0, failed on an instance with no items, and applied a
  Change that follows a Modification of the Block to the old data

- `CoreDPBinaryKnapsackSolver` could return the optimum less one: a bound
  computed in floating point that is mathematically an integer could land
  just below it and lose a unit when rounded, which bounds now do past a
  relative tolerance in the direction that can only loosen them; the case is
  in the tester

- `CoreDPBinaryKnapsackSolver::compute()` releases the lock of the Solver
  before passing on an exception thrown by the solve of the core (as the
  external solvers of the derived classes may do), instead of leaving it
  locked

- the data archive is extracted by `cmake -E tar`, which also works with the
  tar of macOS, where the option `--warning=no-unknown-keyword` of GNU tar
  stopped the build

- the items fixed in `load()` are fixed in their ColVariable too, at the
  value they are fixed to: the ColVariable used to be left free and at 0, so
  that `DPBinaryKnapsackSolver`, which reads the fixings there, took an item
  fixed to 1 for one fixed to 0, and `is_empty()` did not see the fixings at
  all; an R3 copy, which is made by `load()`, had the same defect

- the conditional bounds of the Block, i.e. `get_valid_lower_bound()` and
  `get_valid_upper_bound()`, take each fixed item at the value it is fixed
  to, instead of as a free one: a profitable item of negative weight fixed to
  0 used to be counted in the lower bound, which could then be above the
  optimum

- `fix_x()` on a Subset that is not ordered gives each item the value in the
  same position, as documented: the Subset used to be sorted without the
  values, which then went to other items

- on macOS a program linking the module lost the classes the module
  registers in the factories when the linker dropped the library, as it
  does under `-dead_strip_dylibs`, which conda sets: the target now asks the
  linker for the symbol that forces the module in (`-u`), which ld64,
  unlike the ELF linker, counts as a use of the library

- the step that fetches the data archive of this module says what went wrong
  when it goes wrong: the download is checked, an archive that did not arrive
  is removed instead of being left on disk for the build to take for the real
  one, and the message names the URL. A server that answers with an error page
  used to leave a file of a few bytes there, which made the next build fail
  while extracting it, with the message of `tar` and no mention of the
  download

- the sense of the objective survives a netCDF round trip: `serialize()`
  writes the attribute `Sense` when the problem is a minimization one, and
  `deserialize()` reads it, a file without it describing a maximization
  problem, which is what every file written before this did. The sense used
  to be left at its default by `deserialize()`, so that a minimization
  knapsack read back from a file was a maximization one

- `serialize()` wrote the integrality of the items out of a vector it had
  never sized, i.e. past its end, whenever some item was continuous

## [0.4.0] - 2026-09-12

### Added

- `BinaryKnapsackSolver::get_Solution()` and
  `DPBinaryKnapsackSolver::get_Solution()`, which build the
  BinaryKnapsackSolution out of the data structures of the Solver, without
  writing anything into the BinaryKnapsackBlock and therefore without
  requiring any Variable to exist

- accessor and setter to the variables of `BinaryKnapsackSolution`

- `CoreDPBinaryKnapsackSolver`, the dynamic programming Solver enumerating the
  core of the items around the break item, with dominance among the states

- `bk2nc4` and `knap2nc4`, the converters of the Pisinger and of the knapsack
  text instances to netCDF

### Changed

- `GreedyRelaxationBinaryKnapsackSolver` and
  `IncrementalGreedyRelaxationBinaryKnapsackSolver` are ChangeSolver traits,
  with no Block of their own, as the Branch-and-X of the core wants them;
  GroupChange comes from Change.h

- the version of the module is the git tag of its repository, or the
  VERSION.txt of a release tarball, and the shared library carries it: its
  SONAME is major.minor while the major is 0, and it is installed with an
  RPATH relative to itself, so that an installed tree keeps working wherever
  it is moved

### Fixed

- the efficiency order of the items was built with a comparator that a
  negative weight turns into a non-ordering; it is built in one place only

- the package configuration file finds OpenMP, which the library links

## [0.3.2] - 2024-02-27

### Changed

- makefiles and Cmake files updated to new global SMS++ scheme

- documentation updated accordingly

## [0.3.1] - 2022-08-25

### Added

- set_dual() method to BinaryKnapsackBlock

## [0.3.0] - 2022-06-28

### Added

- added BinaryKnapsackBlockChange

- added Physical Representation for fixed variables

### Changed

- default value for reopt parameter of DPBinaryKnapsackSolver

- avoided un-necessary access to BinaryKnapsackBlock by DPBinaryKnapsackSolver

- significant redesign of DPBinaryKnapsackBlock::compute()

### Fixed

- some bugs

## [0.2.0]  - 2021-07-12

### Added

- First complete release with support for the mixed-integer case

### Fixed

- Correctly dealing with negative weights and profits

- Many tests and fixes

## [0.1.0]  - 2021-04-29

### Added

- First test release.

[Unreleased]: https://gitlab.com/smspp/binaryknapsackblock/-/compare/0.7.0...develop
[0.7.0]: https://gitlab.com/smspp/binaryknapsackblock/-/compare/0.6.0...0.7.0
[0.6.0]: https://gitlab.com/smspp/binaryknapsackblock/-/compare/0.5.0...0.6.0
[0.5.0]: https://gitlab.com/smspp/binaryknapsackblock/-/compare/0.4.0...0.5.0
[0.4.0]: https://gitlab.com/smspp/binaryknapsackblock/-/compare/0.3.2...0.4.0
[0.3.2]: https://gitlab.com/smspp/binaryknapsackblock/-/compare/0.3.1...0.3.2
[0.3.1]: https://gitlab.com/smspp/binaryknapsackblock/-/compare/0.3.0...0.3.1
[0.3.0]: https://gitlab.com/smspp/binaryknapsackblock/-/compare/0.2.0...0.3.0
[0.2.0]: https://gitlab.com/smspp/binaryknapsackblock/-/compare/0.1.0...0.2.0
[0.1.0]: https://gitlab.com/smspp/binaryknapsackblock/-/tags/0.1.0
