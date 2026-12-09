# HemoFlow

HemoFlow is a lattice Boltzmann (LBM) blood-flow solver for patient-specific
cerebral vasculature, with a focus on intracranial aneurysms and their
endovascular treatment. It takes a segmented vessel surface (STL) and its
centerline, voxelizes it, imposes physiological inflow/outflow boundary
conditions and runs a transient, MPI-parallel CFD simulation. Deployed
devices such as flow diverters can be included as **porous volumes** that
add a Darcy–Forchheimer momentum sink to the flow, so that the
haemodynamic effect of a device can be compared against the untreated case.

The solver is built on the [Palabos](https://palabos.unige.ch) library
(D3Q19 lattice, regularized BGK collision with Guo forcing). Palabos is an
external dependency that ships with this repository in `palabos/` (upstream
master commit 4127697 of 3 April 2026, after release 2.3.0, with the two HemoFlow patches in
`patches/palabos/`); it is not developed here.

* Language: C++ (solver), Python (preprocessing and post-processing scripts)
* Parallelism: MPI (Palabos block decomposition)
* License: AGPL v3.0

---

## Contents

1. [Workflow overview](#workflow-overview)
2. [Repository layout](#repository-layout)
3. [Building the solver](#building-the-solver)
4. [Setting up the preprocessor](#setting-up-the-preprocessor)
5. [Preparing a geometry (preprocessor)](#preparing-a-geometry-preprocessor)
6. [Running a simulation (solver)](#running-a-simulation-solver)
7. [Test cases and verification](#test-cases-and-verification)
8. [Known issues and limitations](#known-issues-and-limitations)
9. [Troubleshooting](#troubleshooting)

---

## Workflow overview

```
 vessel surface (.stl, mm)  ─┐
 centerline (.vtp, VMTK)    ─┼─► preprocessor/main.py ──► <name>c.npz ──┐
 flow diverter shell (.stl) ─┘    (+ JSON config)         <name>geometry.nrrd (for inspection in 3D Slicer)
                                                                         │
 inflow waveform (.txt) ─────────────────────────────────┐               │
 simulation config (.xml) ───────────────────────────────┴─► hemoFlow ◄──┘
                                                               │  (mpirun)
                                                               ▼
                                                  <outputDir>/vtkNNNNNN.vti  ──► ParaView / pyvista
```

1. **Preprocessing** (`preprocessor/`, Python) voxelizes the vessel surface at
   the requested resolution, adds a one-voxel wall layer, opens the
   inlet/outlets on the faces of the bounding box, matches every opening to
   a centerline end point (radius and direction), labels the openings and,
   optionally, voxelizes a flow diverter into a porous mask. The result
   goes into a single compressed NumPy archive (`.npz`).
2. **Simulation** (`hemoFlow`, C++/MPI) reads an XML configuration and the
   `.npz` file, sets up the lattice, boundary conditions and porous forcing,
   and integrates a given number of cardiac cycles. VTK image files are
   written during the last cycle.
3. **Post-processing** is done in ParaView or with small `pyvista` scripts
   (see `tests/verification/*/*.py`).

## Repository layout

| Path | Content |
|---|---|
| `hemoFlow.cpp` | Main program: reads config and geometry, sets up the lattice, boundary conditions and the time loop |
| `geometry.h/.cpp` | Reads the geometry file on the main process and distributes it to the other processes |
| `opening.h/.cpp` | `OpeningHandler`: inlet/outlet boundary conditions, velocity/pressure profiles, time-scale (waveform) functions |
| `porous.h` | Porous (flow diverter) momentum sink as Palabos data processors |
| `rheology.h`, `nonNewtonian.h` | Carreau–Yasuda model and its shear-rate solver (plain C++); the Palabos dynamics and output functionals that use it |
| `io.h/.cpp` | VTK output (and unused HDF5/NPZ writers), directory helpers |
| `globals.h`, `helper.h` | Lattice/dynamics typedefs, compile-time switches, geometry labels, small vector types |
| `CMakeLists.txt` | Build script (builds Palabos as a static library and links `hemoFlow`) |
| `template_config.xml` | Annotated solver configuration template (also in `testcase/`) |
| `preprocessor/` | Python voxelization and opening-detection tools (`main.py` is the entry point) |
| `testcase/` | Example aneurysm geometries (NAP126, NAP180) with a PED 5×20 flow diverter and example configs |
| `tests/verification/` | Verification cases: straight pipe (Poiseuille, Carreau–Yasuda), bifurcation flow split (Murray), Aneurisk C0002 |
| `tests/sensitivity/`, `tests/uncertainty/` | [EasyVVUQ](https://github.com/UCL-CCS/EasyVVUQ) sensitivity and uncertainty campaigns |
| `doc/VV/` | Verification and validation notebook (`hemoflow_VV.ipynb`) and its data |
| `doc/paraview_wss_calc.txt` | How to compute wall shear stress in ParaView from the stress output |
| `palabos/` | Vendored Palabos library (external dependency): `src/`, `externalLibraries/` and `dco/` of upstream master commit 4127697 (after 2.3.0), patched |
| `patches/palabos/` | The HemoFlow patches to Palabos, each with the reason; `scripts/setup_palabos.sh` applies them |
| `external/` | Vendored [HighFive](https://github.com/BlueBrain/HighFive) (HDF5 C++ wrapper) and [cnpy](https://github.com/rogersce/cnpy) (`.npz` reader) |
| `scripts/`, `utils/` | Palabos setup (`setup_palabos.sh`), one GPU per MPI rank (`gpu_bind.sh`), cluster job/environment scripts and small helpers (output compression) |

---

## Building the solver

### Requirements

| Dependency | Notes |
|---|---|
| C++ compiler | GCC or Clang with C++20 support (Palabos requires it; tested with GCC 13 and 15) |
| CMake | ≥ 3.13 |
| MPI | e.g. OpenMPI or MPICH |
| zlib | Needed to read the compressed geometry files |
| Parallel HDF5 | Optional. Enables the HDF5/XDMF writer in `io.cpp`, which the solver does not call at the moment. Without it the build simply skips that writer. |

Palabos, HighFive and cnpy come with the repository; nothing else needs
to be downloaded.

`palabos/` is upstream Palabos at a pinned commit with the patches of `patches/palabos/`
applied. `scripts/setup_palabos.sh` creates it from these: it fetches the commit from
gitlab.com, applies the patches and keeps only what the build uses. `--check` compares an
existing `palabos/` with that result and lists any differences; `--force` replaces it.
`palabos/HEMOFLOW_PATCHES` records the commit and the patches. CMake stops with a message
when this record does not match `scripts/setup_palabos.sh` and `patches/palabos/`, because an
unpatched Palabos fails to link and gives wrong results on several GPU blocks. Change
Palabos only through a new patch in `patches/palabos/`, then run
`scripts/setup_palabos.sh --force`.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j 8
```

The executable is `build/hemoFlow`. The first build compiles all of Palabos
and takes a few minutes; later builds only recompile the HemoFlow sources.

`build/hemoUnitTests` (also run by `ctest --test-dir build`) checks that the per-cell physics
of `cellPhysics.h` reproduces the Palabos and HemoFlow CPU code bit for bit, in single and
double precision.

Tested toolchains (November 2026):

* **Ubuntu 24.04 system packages**: GCC 13.3, CMake 3.28, OpenMPI 4.1.6, no
  HDF5 (`sudo apt install build-essential cmake openmpi-bin libopenmpi-dev zlib1g-dev`).
  Add `libhdf5-openmpi-dev` for the HDF5 writer (not tested).
* **conda-forge**, no root access needed: GCC 15.3, CMake 4.4, OpenMPI 5.0, parallel HDF5 2.2:

  ```bash
  conda create -n hemoflow-build -c conda-forge --override-channels \
      cxx-compiler cmake make openmpi "hdf5=*=mpi_openmpi*" zlib
  conda activate hemoflow-build
  ```

On HPC clusters, load a compiler, CMake and MPI module and build as above.
`scripts/snellius_env.sh` lists the modules used on SURF Snellius in 2021;
current module versions will differ.

### Build options

| Option | Default | Meaning |
|---|---|---|
| `CMAKE_BUILD_TYPE` | `Release` | `Release` (`-O3`), `RelWithDebInfo`, or `Debug` (`-O0 -g -DPLB_DEBUG`, executable `hemoFlowd`) |
| `ENABLE_MPI` | `ON` | Build with MPI |
| `BUILD_HDF5` | `ON` | Use parallel HDF5 if it is found (a warning is printed otherwise) |
| `CMAKE_CXX_STANDARD` | `20` | C++ standard; Palabos needs at least C++20 |
| `HEMOFLOW_PRECISION` | empty | `single` or `double` floating-point type of the solver; empty means `single`; use `double` as the reference for verification. Single-precision builds flush denormal floats to zero on the CPU. |
| `HEMOFLOW_GPU` | `OFF` | GPU build with `nvc++` (see below; in development) |
| `HEMOFLOW_STDPAR` | `gpu` | GPU build: `gpu`, or `multicore` to run the same parallel code on CPU threads |
| `HEMOFLOW_GPU_ARCH` | `ccnative` | GPU build: target compute capability, e.g. `cc86` (RTX A1000), `cc80` (A100), `cc90` (H100) |

### GPU build (in development)

The port to NVIDIA GPUs is documented in [doc/dev/TODO-GPU.md](doc/dev/TODO-GPU.md). The GPU
build compiles HemoFlow and Palabos with `nvc++ -stdpar` from the NVIDIA HPC SDK (tested with
26.11) and runs the time loop on one or several GPUs, in single precision by default.

```bash
cmake -S . -B build-gpu -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER=nvc++ -DHEMOFLOW_GPU=ON \
      -DMPI_CXX_COMPILER=$NVCOMPILERS/$NVARCH/26.11/comm_libs/mpi/bin/mpicxx
cmake --build build-gpu -j 8
mpirun -np 16 ./build-gpu/hemoFlow case.xml     # the SDK's mpirun
./build-gpu/gpuSmoke 64 1 200 hemo   # GPU check: n, blocks per axis, steps, model (bgk|hemo|carreau)
```

**Where the GPU build runs a case.**
- **GPU.** One dense block per GPU, in single precision. With one GPU the whole domain is one
  block on the GPU of MPI rank 0; the other ranks give back their GPU memory and wait for the
  end. With several GPUs (see below) the domain is split into one block per GPU.
- **CPU fallback.** At start-up the solver estimates the GPU memory of each block (about
  190 bytes per voxel of the geometry's bounding box in single precision, e.g. 4.3 GB for
  NAP180 at 20 M voxels) and compares it with the free memory of its GPU. If the case does not
  fit, it runs on the CPU instead, with the sparse multi-block decomposition (`<sparse>`,
  `<blockSize>`) on all MPI ranks of the launch.
- **Not on the GPU yet,** also run on the CPU:
  - free-outflow openings;
  - `LES 1`;
  - openings that touch an edge of the bounding box (geometry files of older preprocessor
    versions).
- **On the GPU:** velocity, Murray and pressure openings (also with waveforms), Newtonian and
  Carreau-Yasuda fluid, flow diverters (porous voxels with their resistance multipliers).
- **How to launch.** Start the GPU build with as many MPI ranks as the CPU fallback should use.
  The log says where the case runs and why (`Execution: GPU ...` or `Execution: CPU (...)`).
  `<simulation><device>` forces one or the other.
- **Several GPUs.** On each node the ranks, in rank order, take one GPU each; ranks beyond the
  number of GPUs wait. The blocks exchange their boundaries over MPI, and the log lists the
  GPU and the block of every rank. Results are the same as on one GPU (tested with several
  ranks sharing one GPU; speed on a machine with several GPUs not measured yet). Let the
  launcher give each rank its own GPU, otherwise every rank also keeps a CUDA context of about
  120 MB on the first GPU of the node:

  ```bash
  srun --ntasks-per-node=4 --gpus-per-task=1 ./build-gpu/hemoFlow case.xml      # Slurm
  mpirun -np 4 scripts/gpu_bind.sh ./build-gpu/hemoFlow case.xml                # Open MPI or MPICH
  ```

  Each GPU should hold a few million voxels at least: the exchange does not overlap the
  computation.

**Results and speed** (RTX A1000, details in TODO-GPU.md).
- **Accuracy.** A GPU build in double precision gives the output of the CPU build, to round-off
  (also with a flow diverter). In single precision it agrees with the CPU single-precision
  build to float rounding (about 10⁻⁶, up to 3·10⁻⁵ at peak systole), over full cardiac cycles
  of the verification cases (pipe, Carreau pipe, C0002 Murray split, NAP180 with flow
  diverter). Against the CPU in double precision, a full cycle of NAP180 with its flow
  diverter differs by at most 0.024 % of the peak velocity (0.01 % next to the device) and
  0.04 Pa. The pipe (test case 1) gives 78.70 Pa on the GPU against 78.72 Pa for the CPU in
  double precision; the Carreau pipe and the Murray split give the CPU's results.
- **Speed.** The pipe validation (80 k steps) takes 67 s on the GPU against 263-358 s on 16 CPU
  cores. NAP180 at 5 M voxels with its flow diverter runs at about 720 M cell updates/s, for
  Newtonian and Carreau blood alike: 2.8 s for 400 steps, against about 8 s for the 16-core
  single-precision CPU run.
- **Output.** At 5 M voxels an output of velocity and pressure takes about 0.65 s and a
  checkpoint about 2 s (16 CPU ranks: about 3 s per output).
- **Size.** One 8 GB GPU holds NAP180 at 20 M voxels as one block (4.3 GB) and runs it at about
  810 M cell updates/s; the run needs about 11 GB of host memory. One block per GPU is also the
  fastest layout: the sparse decomposition on the GPU allocates fewer cells but is slower
  (TODO-GPU.md, Phase 6).

Output files and checkpoints have the same format on GPU and CPU; a run can be restarted on
either.

**MPI.**
- Use the `mpirun` that belongs to the MPI a binary was built with. With the HPC SDK first in
  `PATH`, `mpirun` is the SDK's Open MPI 5; a GCC build against the Ubuntu Open MPI then needs
  `/usr/bin/mpirun`.
- The GPU build sets `UCX_TLS=^cuda` and `OMPI_MCA_coll_ucc_enable=0` before `MPI_Init`, unless
  they are already set. With the CUDA parts of HPC-X's UCX and UCC, CPU runs of the GPU build
  were several times slower, and the waiting ranks of a GPU run crashed at the end. Messages
  between GPUs then go through host memory. On a cluster with several GPUs per job, CUDA-aware
  transports (e.g. `UCX_TLS=all`, set before the launch) may make the exchange faster; not
  tested yet.

Compile-time switches in `globals.h`:

| Macro | Default | Meaning |
|---|---|---|
| `LES` | `0` | Smagorinsky LES. The Smagorinsky dynamics has no force term, so flow diverters have no effect with `LES 1`. Cannot be combined with the Carreau fluid model. |
| `DESCRIPTOR`, `BackgroundDynamics` | D3Q19, `GuoExternalForceCompleteRegularizedBGKdynamics` | Lattice and collision model |

---

## Setting up the preprocessor and post-processing

The preprocessor and the verification/post-processing scripts share one
environment, `hemoflow` (Python 3.12, NumPy 2, SciPy, VTK, `pynrrd`, `pyvista`,
`pandas`, `matplotlib`), defined in `environment.yml` in the project root:

```bash
conda env create -f environment.yml    # creates the env "hemoflow"
conda activate hemoflow
```

The UQ campaigns need `easyvvuq` (and `dask`), which does not support NumPy 2
yet. Keep them in a separate environment:

```bash
conda create -n easyvvuq -c conda-forge python=3.12 "numpy<2" pandas dask
conda activate easyvvuq && pip install easyvvuq
```

---

## Preparing a geometry (preprocessor)

```bash
conda run -n hemoflow python preprocessor/main.py path/to/case_vox.config
```

All file names in the config are relative to the config file's directory, and
all outputs are written there.

### Input requirements

* **Vessel surface** (`.stl`): triangulated surface in **millimetres** (the
  factor `SI_FACTOR = 0.001` is hard-coded in `main.py`). Every inlet/outlet
  must be a flat cut that lies on a face of the axis-aligned bounding box of
  the surface, either left open or closed with a flat cap. Openings may touch
  edges and corners of the bounding box, and other parts of the vessel may run
  close to a face that has an opening. Apart from the cuts the surface must
  be closed.
* **Centerline** (`.vtp`), e.g. from `vmtkcenterlines`: one polyline per
  outlet, each starting at the inlet and ending at that outlet, carrying the
  point array `MaximumInscribedSphereRadius`. The start point defines the
  inlet; every opening gets its radius and direction from the centerline.
* **Flow diverter** (optional): a surface mesh of the deployed device in the
  same coordinate frame as the vessel, as `<stent_mesh_base>mesh.stl`. Rays
  along the three axes through the voxel centres are intersected with it;
  every voxel inside the lumen where a ray crosses the device becomes a porous
  voxel.

### Configuration file (JSON)

Example (`tests/verification/0-pipe/input/input_pipe_vox.config`):

```json
{
"geometry_original_stl" : "pipe_Srf_prep.stl",
"centerline_vtp" : "pipe_Ctl_prep.vtp",
"stent_mesh_base" : "stent_",
"target_elements" : "1000000",
"target_dx" : "0.3",
"output_base_name" : "vox_pipe_"
}
```

| Key | Required | Meaning |
|---|---|---|
| `geometry_original_stl` | yes | Vessel surface STL (mm) |
| `centerline_vtp` | yes | Centerline VTP |
| `stent_mesh_base` | yes (may be `""`) | Prefix of the flow diverter files: `<prefix>mesh.stl` is the geometry. `""` = no device. A configured but missing file is an error. |
| `stent_folder` | no | Alternative to `stent_mesh_base`: uses `<stent_folder>/<stent_folder>_<config dir name>_stent_mesh.stl` |
| `target_elements` | yes | Target number of voxels in the bounding box. Sets the resolution when `target_dx` is absent. |
| `target_dx` | no | Target voxel size in **mm**. Overrides `target_elements`. The final `dx` is adjusted slightly so that the domain spans a whole number of voxels; the exact value is printed and stored in the output. |
| `output_base_name` | yes | Prefix for all output files |
| `cutWidth`, `distance` | – | Legacy keys, ignored (still present in several shipped configs) |

Further options are constants at the top of `preprocessor/main.py`:
`SI_FACTOR`, `DEBUG_MODE` (writes intermediate `.nrrd` files) and
`INHOMOGEN` (per-voxel resistance multipliers from `<stent_mesh_base>values.vtp`,
see below; without it every device voxel gets the multiplier 1).

### How it works

1. Open ends of the surface are closed with flat caps.
2. The surface is voxelized with VTK (`vtkPolyDataToImageStencil`): a voxel is
   fluid if its centre lies inside the surface. The grid covers the whole
   bounding box.
3. A one-voxel wall is added around the fluid.
4. The caps on the bounding-box faces are the openings. They are matched to the
   centerline end points (inlet, outlets). Only the wall voxels directly in
   front of each cap are turned into opening voxels; the rest of that layer
   stays wall.
5. The flow diverter is voxelized and restricted to the lumen. With
   `INHOMOGEN`, every device voxel takes the resistance multipliers of the
   nearest point of `<stent_mesh_base>values.vtp` (point arrays
   `linearMultiplier` and `quadraticMultiplier`, dimensionless, ≥ 0). The
   shipped `PED_5x20_values.vtp` holds the deployment descriptors `Density`
   and `Expansion` instead; their mapping to multipliers is still open
   ([doc/dev/TODO-FD-INHOMOGEN.md](doc/dev/TODO-FD-INHOMOGEN.md)).
6. Every run checks that the fluid meets the outside only through the openings
   (leak check) and that the fluid is one connected region.

Geometry files made before November 2026 used a pure-Python scan-line
voxelizer. Compared with it, vessels are now about half a voxel narrower (the
fluid volume matches the surface within ~0.5 % instead of being 6–8 % too
large), flow diverter shells are about 25 % thinner (the old projections were
shifted against each other), and openings are one voxel layer further out.
Simulation results therefore change slightly when a case is re-voxelized.

### Outputs

* `<output_base_name>c.npz`: simulation input for `hemoFlow`
* `<output_base_name>geometry.vti`: the voxel labels (point data `label`) as
  VTK image data in the coordinates of the input STL (points at the voxel
  centres). It overlays the STL and the solver output in ParaView. With a
  flow diverter it also holds the resistance multipliers
  (`linearMultiplier`, `quadraticMultiplier`).
* `<output_base_name>geometry.nrrd`: the same label volume for 3D Slicer, with
  spacing and origin in STL coordinates (space `left-posterior-superior`, the
  frame in which Slicer reads STL files by default)

Contents of the `.npz` archive (all arrays C-ordered):

| Array | Type, shape | Meaning |
|---|---|---|
| `geometryFlag` | int16, (Nx, Ny, Nz) | Voxel labels (table below) |
| `dx` | float64, (1,) | Voxel size [m] |
| `origin` | float64, (3,) | Centre of voxel (0, 0, 0) in the frame of the input STL [m] |
| `lengthUnit` | float64, (1,) | Length of one unit of the input STL [m] (`SI_FACTOR` in `main.py`, 0.001 for mm) |
| `openingIndex` | int16, (N,) | Label of each opening |
| `openingRadius` | float64, (N,) | Centerline radius at each opening [m] |
| `openingNormal` | float64, (N, 3) | Unit direction of each opening, pointing **into** the domain |
| `openingCenter` | float64, (N, 3) | Centre of each opening [voxel indices] |
| `openingNormalizedQRatio` | float64, (N,) | r³ / Σ r³ over the outlets (diagnostics) |
| `stent` | int16, (Nx, Ny, Nz) | 1 in the porous (flow diverter) voxels, only if a device was given |
| `linearMultiplier`, `quadraticMultiplier` | float32, (Nx, Ny, Nz) | Per-voxel multipliers of `linCoeff` and `quadCoeff` (1 in the device voxels of a uniform device, 0 elsewhere), only if a device was given. Geometry files made before November 2026 have unused `linear`/`quadratic` arrays instead; the solver then uses 1 in every device voxel. |

### Voxel labels

| Label | Meaning | Treatment in the solver |
|---|---|---|
| 0 | Outside the vessel | No dynamics |
| 1 | Wall | Bounce-back (no-slip) |
| 2 | Fluid | Fluid |
| 10 | **Inlet**: the opening at the start of the centerline | Boundary condition from config |
| 11 | The **smallest** outlet (by centerline radius) | Boundary condition from config |
| 12, 13, … | The other outlets, by decreasing radius | Boundary condition from config |
| 20 | Fluid voxels inside the flow diverter (for visualization) | Fluid; the porous forcing comes from the `stent` array and the multipliers |

`openingIndex` lists the labels in the order 10, 12, 13, …, 11. The solver's
start-up log prints the face, centre, direction and size of every opening,
which helps to identify the labels.

---

## Running a simulation (solver)

```bash
mpirun -np 8 ./build/hemoFlow path/to/case.xml [-d] [-c]
```

| Flag | Meaning |
|---|---|
| `-d`, `--debug` | Every 200 steps, print the imposed and the measured flow rate of every opening and the net mass balance |
| `-c`, `--checkpoint` | Restart from the checkpoint in `<outputDir>` (use the same number of MPI processes and the same `sparse` and `blockSize` settings) |
| `-h`, `--help` | Usage |

Paths inside the XML file (geometry, waveforms, output directory) are
relative to the directory of the XML file, or absolute. Configuration errors
(missing or unknown tags, labels that are not in the geometry, unreadable
waveforms, …) stop the solver with a message before the simulation starts.

By default the domain is split into cubes of `blockSize` lattice nodes and
only the cubes that contain the vessel are allocated (sparse decomposition).
For NAP180 at 20 M voxels this keeps 18.6 % of the bounding box at block size
24 and runs 2.6× faster than allocating the whole box (`<sparse>false</sparse>`)
on 20 processes. Block sizes of 16–32 work best; at 50 the run is 30 % slower.
Small cases may have fewer blocks than processes (the pipe of test case 1 has
18); the solver then prints a note, and a smaller `blockSize` helps.
Results do not depend on the decomposition or on the number of processes:
sparse and dense runs are bit-identical.

Only the main MPI process reads the geometry file; every other process
receives just the part of the voxel data it simulates. Memory per process
therefore scales with its share of the domain (NAP180 at 20 M voxels on 8
processes needs ~230 MB per process instead of ~570 MB). Boundary conditions
are set on the opening voxels only, so openings on the same face can be
arbitrarily close to each other.

### Physical model and units

* All solver inputs are in SI units (m, s, Pa). (The preprocessor's
  `target_dx` and the STL are in mm.)
* The fluid is Newtonian by default: blood with ν = 3.22·10⁻⁶ m²/s and
  ρ = 1055 kg/m³. With `<model>carreau</model>` in the `<fluid>` section it is
  shear-thinning, following the Carreau–Yasuda law

  μ(γ̇) = μ∞ + (μ0 − μ∞) (1 + (λ γ̇)^a)^((n − 1)/a),

  by default blood after Cho and Kensey (1991): μ0 = 0.056 Pa·s,
  μ∞ = 0.00345 Pa·s, λ = 3.313 s, n = 0.3568 and a = 2 (the Carreau model).
  Every cell takes its viscosity from its own shear rate at every time step.
  The shear rate itself depends on the viscosity, and the solver solves this
  relation to round-off, in the precision of the build (`rheology.h`). ρ scales the pressure and stress
  values and, for the Carreau model, converts μ to ν.
* If `<dt>` is given, the relaxation rate follows from dx, dt and ν. If it is
  omitted, ω = 1 and dt = dx²/(6ν). For the Carreau model ν is the lowest
  viscosity, μ∞/ρ, which sets the stability limit; the log shows the range
  of ω. The solver warns when ω > 1.9 or when the peak inlet velocity
  exceeds 0.1 in lattice units. Both warnings mean dt should be reduced.

### Configuration file (XML)

An annotated template is in `template_config.xml` (same as
`testcase/template_config.xml`). The top-level sections are `<simulation>`,
`<fluid>`, `<geometry>` and `<flowdiverter>`.

**`<simulation>`**

| Tag | Required | Meaning |
|---|---|---|
| `dt` | no | Time step [s] (see above) |
| `cycle` | yes | Number of cardiac cycles to simulate. Output is written only during the last cycle. |
| `saveFrequency` | yes | Output interval [s], ≥ `dt` |
| `outputDir` | yes | Output directory, created if missing |
| `outputFields` | no | Space-separated list of `velocity`, `pressure`, `stress`, `viscosity`. Default: `velocity pressure`. |
| `outputCoordinates` | no | Units of the output grid: `stl` (default) = the coordinates of the input STL (usually mm), so the output overlays the STL; `m` = meters. The fields are in SI units either way. |
| `checkpointFrequency` | no | Checkpoint interval [s]. Without it, checkpointing is disabled. |
| `mode` | no | Boundary-condition mode: none (default), `murray` or `pzero`, see below |
| `sparse` | no | `true` (default): only allocate the blocks that contain the vessel. `false`: allocate the whole bounding box. Both give identical results. |
| `blockSize` | no | Block size of the sparse decomposition [lattice nodes], default 24 |
| `device` | no | GPU build only: `auto` (default) runs on the GPU when the case is supported there and fits its memory, otherwise on the CPU; `gpu` makes that an error instead; `cpu` always runs on the CPU. See "GPU build". |

The **simulated time is `cycle` × period**, where the period is the last time
entry of the first waveform file found among the openings. At least one
opening must have a `timeScaleFunction`; for steady inflow use a two-point
constant file, whose last time sets the length of a "cycle".

**`<fluid>`** (optional):

| Tag | Model | Meaning |
|---|---|---|
| `model` | | `newtonian` (default) or `carreau` (Carreau–Yasuda, see above) |
| `density` | both | [kg/m³], default 1055 |
| `kinematicViscosity` | newtonian | [m²/s], default 3.22·10⁻⁶ |
| `mu0`, `muInf` | carreau | Zero- and infinite-shear viscosity [Pa·s], default 0.056 and 0.00345 (0 < `muInf` ≤ `mu0`) |
| `lambda` | carreau | Relaxation time [s], default 3.313 |
| `n` | carreau | Power-law index, 0 < `n` ≤ 1, default 0.3568 |
| `a` | carreau | Yasuda exponent, > 0, default 2 (Carreau) |

A parameter of the other model (e.g. `kinematicViscosity` with `carreau`) stops
the solver with an error.

**`<geometry>`**

* `file`: the `.npz` file from the preprocessor.
* `opening_0`, `opening_1`, …: one block per opening. The number in the tag
  is a running index from 0 to N−1 (N = number of openings in the geometry
  file) and is unrelated to the label:

| Tag | Meaning |
|---|---|
| `name` | Free text, used in the log |
| `type` | 1 = velocity, 2 = Murray outlet, 3 = pressure, 4 = free outflow |
| `label` | Voxel label of the opening (10, 11, …) |
| `timeScaleFunction` | Waveform file (optional) |
| `parameter` | Velocity openings (required): mean velocity [m/s]. Pressure openings: gauge pressure [Pa] (default 0). Ignored for Murray and free-outflow openings. |

**Opening types**

| Type | Boundary condition |
|---|---|
| 1 velocity | Parabolic (Poiseuille) profile on the opening, oriented along the centerline direction, zero at the fitted ellipse, with peak velocity 2 × `parameter`, multiplied by the waveform. A negative value gives an outflow. Because the opening is discrete, the actual mean velocity differs slightly from `parameter`; the log prints the actual flow rate and mean velocity. |
| 2 Murray | Velocity outlet whose flow rate is set every time step by Murray's law, Q_i = Q_in · d_i³ / Σ d_j³ (Q_in: net flow of all velocity openings; Σ over all other openings), [Chnafa et al., AJNR 2018](https://doi.org/10.3174/ajnr.A5484). The imposed flux of the discrete profile matches Q_i exactly. |
| 3 pressure | Gauge pressure `parameter` [Pa], multiplied by the waveform if one is given |
| 4 free outflow | Palabos `VirtualOutlet` |

**Boundary-condition modes** (`<simulation><mode>`)

| Mode | Behaviour |
|---|---|
| *(absent)* | Every opening must be described by an `opening_i` block |
| `murray` | Label 10 (inlet) becomes a velocity inlet with `parameter` and `timeScaleFunction` from `opening_0`. Label 11 (smallest outlet) becomes a 0 Pa pressure outlet, all other openings Murray outlets. Only `opening_0` is read. |
| `pzero` | Label 10 becomes a velocity inlet (from `opening_0`), all other openings 0 Pa pressure outlets |

**`<flowdiverter>`** (required if the geometry contains a `stent` array)

| Tag | Meaning |
|---|---|
| `linCoeff` | Linear (Darcy) coefficient *a* [Pa·s/m] |
| `quadCoeff` | Quadratic (Forchheimer) coefficient *b* [Pa·s²/m²] |

In every porous voxel the force density −(*m*<sub>lin</sub>·*a* + *m*<sub>quad</sub>·*b*·|**u**|)·**u**/dx
is applied, with the voxel's resistance multipliers *m*<sub>lin</sub> and *m*<sub>quad</sub> from the
geometry file (1 for a uniform device). The force opposes the local velocity and
does not depend on the flow direction relative to the grid. The coefficients
therefore describe the pressure drop across **one voxel-thick layer**,
Δp = *a*·u + *b*·u²; the total resistance of a device scales with its thickness
in voxels. The start-up log gives the number of porous voxels and the range of
the multipliers.

Before November 2026 the quadratic term was taken per velocity component
(*b*·u<sub>i</sub>|u<sub>i</sub>|), which is weaker for flow oblique to the grid axes (by up to
1.73 times). Runs with `quadCoeff` ≠ 0 therefore differ from older results;
runs with `quadCoeff` = 0 are unchanged.

### Waveform (time-scale function) files

Plain text: the first line is the number of samples *N*, followed by *N*
lines `time[s] value`. Times start at 0 and increase; the last time is the
period. The value multiplies `parameter`, values are linearly interpolated,
and the curve repeats every period, so the first and last values should
match (the solver warns otherwise). Example
(`testcase/input/cerebral_flowrate.txt`, normalised ICA waveform with a
0.8 s period):

```
124
0	0.2161882
0.004713109	0.217917705
...
0.8	0.2161882
```

### Output

* `<outputDir>/vtkNNNNNN.vti` (NNNNNN = iteration): VTK image data, written
  every `saveFrequency` during the last cycle, with the fields selected in
  `outputFields`:
  * `velocity [m/s]`
  * `pressure [Pa]`: gauge pressure, 0 at the reference density
  * `stress [Pa]`: viscous stress tensor (components xx, xy, xz, yy, yz, zz),
    for wall shear stress; see `doc/paraview_wss_calc.txt`. With the Carreau
    model it uses the local viscosity of every cell.
  * `viscosity [Pa s]`: dynamic viscosity (constant for a Newtonian fluid)
* Stress and viscosity are only meaningful in fluid voxels; wall and outside
  voxels carry placeholder values.
* The grid is in the coordinates of the input STL: in ParaView the output, the
  original STL, the centerline and `<output_base_name>geometry.vti` overlay
  without any transform. Each grid point is a voxel centre. Only the grid
  coordinates are in STL units (usually mm); the fields stay in SI units. So
  ParaView filters that differentiate or integrate over space (Gradient,
  vorticity, Integrate Variables) give per-mm or mm² results. Use
  `<outputCoordinates>m</outputCoordinates>` for a grid in meters. (Geometry
  files from older preprocessor versions have no `lengthUnit`, so the grid is
  in meters; files without an `origin` start at (0, 0, 0).)
* The log lists the centre of every opening in output grid coordinates, which
  helps to find the labels in ParaView.
* Checkpoints (if enabled): `checkpoint_lattice.dat` and
  `checkpoint_parameters.dat`, with the previous checkpoint kept as `*_old.dat`.
* The log (stdout) contains the derived lattice parameters and, for every
  opening, its label, face, radius, centre, direction, size and imposed flow
  rate.

---

## Test cases and verification

All examples are run from inside their directory, so the relative paths in
the configs resolve. Voxelized geometries (`*.npz`, `*.nrrd`) and `output*/`
directories are git-ignored. Timings below are from a 24-core workstation.

### 1. Straight pipe, Poiseuille flow (`tests/verification/0-pipe`), quick check

251 k voxels (436 × 24 × 24, dx ≈ 0.3 mm). The pipe has a 6.5 mm diameter and
a 0.45 m/s mean inflow, with a 0 Pa outlet and a flow diverter shell with zero
resistance. The run covers 1.6 s (80 k steps).

```bash
cd tests/verification/0-pipe/input
conda run -n hemoflow python ../../../../preprocessor/main.py ./input_pipe_vox.config   # ~1 s
cd ..
mpirun -np 8 ../../../build/hemoFlow pipe.xml                                        # ~7 min on 10 cores
conda run -n hemoflow python pressure_drop.py .
```

`pressure_drop.py` compares the pressure drop between ¼ and ¾ of the pipe
length with Hagen–Poiseuille for the simulated lumen, and writes
`output.csv` with the profile plot and data next to it (`output_profile.png`, `output_profile.csv`).

**Reference result** (November 2026, current preprocessor):

| Quantity | Value |
|---|---|
| Inlet / outlet flow rate | 1.483·10⁻⁵ / 1.485·10⁻⁵ m³/s (0.1 % apart; mean inlet velocity 0.445 m/s) |
| Pressure drop over the central 65 mm | 78.7 Pa |
| Hagen–Poiseuille for the simulated lumen (6.51 mm) | 74.9 Pa (+5.1 %) |

At Re ≈ 900 the laminar entrance length (≈ 0.05·Re·D ≈ 290 mm) is longer
than the pipe (130 mm), so a pressure drop slightly above Poiseuille is
expected. With geometry from the previous (scan-line) preprocessor the same
run gave 80.6 Pa at a 3.6 % higher flow rate (mean inlet velocity 0.464 m/s).
The earlier V&V result (`doc/VV`, 90.7 Pa at 0.5 m/s) was obtained with that
older geometry.

**Carreau–Yasuda blood** (`carreau.xml`, default blood parameters) and its
Newtonian twin (`newtonian.xml`, viscosity μ∞): steady flow at a mean velocity
of 0.05 m/s (Re = 100 at μ∞), so that the flow is fully developed in the middle
of the pipe; dt = 10⁻⁴ s, 4.8 s (48 k steps).

```bash
mpirun -np 10 ../../../build/hemoFlow carreau.xml      # ~5 min on 10 cores
mpirun -np 10 ../../../build/hemoFlow newtonian.xml    # ~3.5 min
conda run -n hemoflow python carreau_profile.py carreau.xml --calibrate newtonian.xml
conda run -n hemoflow python carreau_profile.py newtonian.xml
```

`carreau_profile.py` compares the flow between 45 % and 80 % of the length
with the semi-analytical solution of fully developed flow at the same flow
rate. The shear stress is G r/2 (G = −dp/dx), the shear rate follows from
μ(γ̇) γ̇ = G r/2, and the velocity is the integral of the shear rate from the
wall. The staircase wall makes the pipe act slightly narrower than the radius
of its lumen area: the Newtonian twin needs 7.7 % more pressure gradient than
Hagen–Poiseuille for that radius. `--calibrate` instead uses the radius for
which Hagen–Poiseuille reproduces the Newtonian twin (3.192 instead of
3.252 mm), which removes this grid effect from the Carreau comparison. The
script also writes `profile_<config>.png`.

**Reference result** (November 2026):

| Quantity | Carreau | Newtonian twin |
|---|---|---|
| Pressure gradient, simulated | 220.2 Pa/m | 139.8 Pa/m |
| Analytical, lumen-area radius | 206.9 Pa/m (sim. +6.5 %) | 129.8 Pa/m (sim. +7.7 %) |
| Analytical, calibrated radius | 219.9 Pa/m (sim. +0.1 %) | 139.8 Pa/m (by construction) |
| Velocity profile, RMS error (calibrated) | 0.7 % of the peak | 0.7 % of the peak |
| Viscosity output against μ(γ̇(r)), median (calibrated) | 0.7 % (0.0052–0.011 Pa·s) | – |
| Shear stress output against G r/2, median | 1.5 % | 2.0 % |
| Change between the last two outputs | 2·10⁻⁵ of the peak velocity | 2·10⁻⁵ of the peak velocity |

Shear thinning raises the pressure gradient by 57 % over Newtonian blood at μ∞
and flattens the profile (peak / mean velocity 1.89 instead of 2.05).

### 2. Aneurysm with flow diverter (`testcase/`)

NAP180 sidewall aneurysm with a PED 5×20 flow diverter (NAP126 is also
included). Three voxelization configs are provided in `testcase/input/`:

| Config | Elements | Output | Used by |
|---|---|---|---|
| `voxel_input.config` | 1 M (81 × 71 × 182, dx ≈ 0.36 mm, ~2 s) | `vox_NAP180_ane_c.npz` | `test_Aneurysm.xml` |
| `voxel_input_5M.config` | 5 M | `vox_NAP180_ane_PED_5x20_5M_c.npz` | `test_Velocity/Pressure/Murray/Freeflow.xml` |
| `voxel_input_20M.config` | 20 M | `vox_NAP180_ane_PED_5x20_20M_c.npz` | – |

```bash
cd testcase/input
conda run -n hemoflow python ../../preprocessor/main.py ./voxel_input.config
cd ..
mpirun -np 8 ../build/hemoFlow test_Aneurysm.xml
```

`test_Aneurysm.xml` uses the `murray` mode with steady inflow (0.8 s,
dt = 10⁻⁵ s, 80 k steps on 1 M cells, about 25 min on 22 cores). The other
`test_*.xml` files show the different opening types with the ICA waveform.

### 3. Flow split / Murray's law (`tests/verification/1-flow_split`)

Bifurcation with three outlets, `murray` mode, two cycles of the ICA
waveform.

```bash
cd tests/verification/1-flow_split/input
conda run -n hemoflow python ../../../../preprocessor/main.py ./input_branch_vox.config   # 5 M elements, ~2 s
cd ..
mpirun -np 20 ../../../build/hemoFlow flow_split.xml      # 80 k steps on 5 M cells: ~1-2 h on 20 cores
conda run -n hemoflow python Murray_check.py .
```

`Murray_check.py` measures the flow through each branch 8 voxels inside the
domain and compares the outlets with their Murray share. The solver imposes
the Murray share exactly on the Murray outlets (check with `-d`). In a 0.1 s
run with steady inflow (November 2026), the interior measurement gave
+0.3 % and 0.0 % for the two Murray outlets, +9 % for the still-settling
0 Pa outlet, and inflow and outflow within 1 %.

### 4. Aneurisk C0002 (`tests/verification/2-aneurisk_C0002`)

Sidewall aneurysm from the
[Aneurisk](https://ecm2.mathcs.emory.edu/aneuriskweb/about) database with a
normalised ICA waveform and `murray` outlets. Voxelize (~2 s), then run
`aneurisk.xml`:

```bash
cd tests/verification/2-aneurisk_C0002/input
conda run -n hemoflow python ../../../../preprocessor/main.py ./input_aneurisk_vox.config
cd ..
```

### 5. Sensitivity and uncertainty campaigns (`tests/sensitivity`, `tests/uncertainty`)

EasyVVUQ campaigns that voxelize, run and post-process parameter sweeps over
dx, dt, save interval and inflow velocity. Before running them, edit the
hard-coded `SOFTWARE_PATH` at the top of each `*_campaign.py` /
`*_test.py`. The aneurysm campaigns compute the sac-averaged velocity with
`utils/sack_mean_velocity.py` (run in the `hemoflow` environment; the campaign
itself runs in `easyvvuq`). Results are summarised in `doc/VV/hemoflow_VV.ipynb`.

---

## Known issues and limitations

The full list of open tasks is in [doc/dev/TODO.md](doc/dev/TODO.md).

* Pressure openings use Palabos' finite-difference pressure condition, which
  reads two cells deep. Blocks therefore exchange two layers of cells instead
  of one when the case has a pressure opening, which makes a time step 20 %
  (dense) to 50 % (sparse) slower. Palabos' cheaper local pressure condition
  diverged in the pipe test, so it is not used.
* Openings must be flat cuts on bounding-box faces.
* The velocity `parameter` is the mean velocity of an ideal paraboloid
  (peak = 2 × `parameter`). On the discrete opening the actual mean differs
  slightly (0.445 instead of 0.45 m/s in the pipe case); the log reports it.
* The porous coefficients act per voxel layer, so the resistance of a device
  depends on its voxelized thickness, which varies with its orientation to the
  grid. On NAP180 (dx 0.13–0.36 mm), 76–78 % of the device area is one voxel
  thick along its normal, 15–19 % two voxels (double resistance) and 3–7 % has
  gaps (no resistance). Geometry files made before November 2026 have about
  40 % at two voxels. A device-level, area-weighted model is planned in
  [doc/dev/TODO-FD-INHOMOGEN.md](doc/dev/TODO-FD-INHOMOGEN.md).
* Carreau model:
  * At a pressure opening, Palabos' finite-difference boundary condition
    rebuilds the stress of the opening cells from the velocity gradient with
    a single ω for all of them, the one at μ∞. The viscosity in that one layer
    of cells is therefore not the local one.
  * Velocity openings impose a parabolic (Newtonian) profile; the flow
    develops the blunter non-Newtonian profile downstream of the inlet.
  * The flow diverter coefficients do not scale with the local viscosity.
  * A time step costs about 6 % more than with a Newtonian fluid for NAP180
    at 20 M voxels, and about 60 % more in small cases such as the pipe, where
    the collision dominates. Each cell solves for its shear rate with 3–4
    Newton iterations per step.

---

## Troubleshooting

**Parallel HDF5 from source.** Only needed for the (currently unused) HDF5
writer:

```bash
git clone https://github.com/HDFGroup/hdf5 && cd hdf5 && git checkout hdf5-1_14_0
cmake -S . -B build -DHDF5_ENABLE_PARALLEL=ON -DHDF5_ENABLE_Z_LIB_SUPPORT=ON -DCMAKE_INSTALL_PREFIX=$HOME/opt/hdf5
cmake --build build -j 8 --target install
```

Then configure HemoFlow with `-DHDF5_ROOT=$HOME/opt/hdf5`.

**`No opening has a <timeScaleFunction>`.** Give at least one opening
(normally the inlet) a waveform file; use a two-point constant file for
steady inflow.

**"the surface has N flat caps on its bounding-box faces, but the centerline
has M end points".** An opening is not a flat cut on a bounding-box face, or
the centerline does not end at every opening. Re-clip the geometry so that
every cut lies on a face of the bounding box. Flat parts of the vessel wall
that are flush with a face are recognized and ignored (a note is printed).

**"fluid voxel(s) touch the outside of the vessel or the domain border".** The
surface has a hole that is not one of the openings, or a cap is not flat.
Check the mesh (and the warnings about closed holes) in ParaView or 3D Slicer.

**"closing a hole that is not on a bounding-box face".** The surface has a hole
apart from the openings, which is closed and treated as wall. Check whether it
is a mesh defect or a misplaced cut.

**The simulation diverges (NaN energy).** The solver writes the current state
and exits with code 1. Reduce `dt` (check the ω and velocity warnings at
start-up) or increase the resolution.

---

## License

HemoFlow is released under the GNU Affero General Public License v3.0.
Palabos is distributed under its own license (AGPL v3), see `palabos/COPYING`.
