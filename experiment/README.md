# Regression test case for the MPI → OpenMP refactor

Small Arctic mesh (10 km, 71k nodes, 138k elements), BBM dynamics (120 substeps),
ECMWF + TOPAZ forcing, starting 2026-11-02. 900 s time step.

## Scripts

```bash
# build (macOS): from the nextsim root
source env_compile_macos.bash && nextsim_build -j8

# run: NAME, MPI ranks, OpenMP threads per rank, extra nextsim options
experiment/run_case.sh np1 1 1                 # 1 day (default)
DURATION=0.041666666666666664 experiment/run_case.sh h_np1 1   # 1 hour (4 steps)

# compare final restarts of two runs
python3 experiment/compare_restarts.py experiment/output/np1 experiment/output/omp4
```

`run_case.sh` writes `experiment/output/NAME/{log.txt,time.txt,restart/field_final.*,mesh_final.*}`.
The duration must be a multiple of the mooring output step (4 time steps = 1 h);
add `--moorings.output_timestep=1` to run a single time step.

`compare_restarts.py` compares node-by-node when both runs end on the same mesh;
otherwise it compares the fields averaged onto a 25 km grid, plus the
global totals. `--tol` sets the allowed relative RMS difference (default 0,
i.e. bit-identical), and the script exits non-zero if it is exceeded.

## Phase 0 baseline (Apple M-series, 8 performance + 4 efficiency cores)

| run | ranks | wall time | speed-up | regrids |
|---|---|---|---|---|
| np1 | 1 | 183 s | 1.0 | 6 |
| np2 | 2 | 102 s | 1.8 | 6 |
| np4 | 4 | 59 s | 3.1 | 6 |
| np8 | 8 | 39 s | 4.7 | 7 |

Profile of the 1-rank run (share of total time):

* dynamics 82%: `updateSigma` (BBM) 42%, `gradient sigma` 21%, `sub-solve` 10%,
  `prep elements` 6%, `update` 3%
* remeshing 7% (`checkRegridding` 4%, `interpFields` 2%, `adaptMesh` 1%)
* thermodynamics 6%, output 3%, forcing reload 1.5%

## Reproducibility

* **Repeated runs with the same number of ranks are bit-identical.**
* **Runs with different numbers of ranks are not**, and cannot be. The only
  difference is the summation order at the ~100 nodes on partition boundaries
  (~1e-17 after one substep). BBM amplifies this: about 1% RMS in velocity
  after 1 hour and 10–25% in damage/stress after 1 day, by which point
  the adapted meshes differ. Over 1 day the global totals agree to
  ~1e-4 (ice area, volume) and ~1e-2 (mean damage); concentration and
  thickness on the 25 km grid agree to ~1.5% RMS. That spread is the
  "roundoff envelope" for any change that alters floating-point summation
  order.

Consequence for Phase 1: the useful reference is `np1`. An OpenMP loop that
keeps each value's operation order (element/node loops without reductions,
node gathers in a fixed order) must reproduce `np1` **bit for bit** at any
thread count. Changes that reorder sums should be made serially first, as a
separate step with a new `np1` baseline, and then parallelised.

## One MPI rank, no GMSH

neXtSIM now runs on **one MPI rank** and uses OpenMP threads (`OMP_NUM_THREADS`).
MPI is kept only for OASIS coupling. `FiniteElement::init()` stops with an error if
`M_comm` has more than one rank.

GMSH (the library) is gone. On one rank the GMSH partitioner wrote the root mesh to
`par1<mesh>.msh` unchanged, and the model read it back. `GmshMesh::initFromRoot()`
now builds the same mesh in memory. The options `mesh.partitioner-fileformat`,
`mesh.partitioner`, `mesh.partitioner-space` and `debugging.gmsh_verbose` were removed.

At each remesh the mesh is no longer built several times:
* the old mesh is triangulated once (`InterpFromMesh`) and shared by the conservative
  remapping of the elements and by the interpolation of the nodes;
* the connectivity tables are read from `bamgmesh_root`, which Bamgx writes. The
  separate `BamgConvertMeshx` of the process mesh is gone: its tables were checked to
  be equal at every build;
* `createGraph` and `scatterElementConnectivity` were removed: their outputs were
  never read.

All of this is bit-identical to `ri_t1` at 1, 2, 4 and 8 threads, and from a restart.

Reference for a 12 h run from a restart:
```bash
DURATION=0.5 experiment/run_case.sh rs_t8 1 8 --restart.start_from_restart=true \
    --restart.input_path=$PWD/experiment/output/ri_t1/restart --restart.basename=final
python3 experiment/compare_restarts.py experiment/output/ref_rs_t8 experiment/output/rs_t8
```
