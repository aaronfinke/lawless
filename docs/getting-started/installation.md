# Installation

lawless is built from source. It needs a C++14 compiler, CMake 3.21 or newer,
and these libraries:

| dependency | used for | Ubuntu package | macOS source |
|---|---|---|---|
| clipper 2.1 | cell, symmetry, MTZ classes | `libclipper-dev` | Homebrew `brewsci/bio/clipper4coot` |
| libccp4 8.0 | MTZ file I/O | `libccp4-dev` | Homebrew `brewsci/bio/libccp4` |
| mmdb2 2.0 | needed by clipper | `libmmdb2-dev` | Homebrew `brewsci/bio/mmdb2` |
| cctbx | space groups | `libcctbx-dev` | conda `cctbx-base` |
| boost (headers) | | `libboost-dev` | Homebrew `boost` |
| Eigen 3.4 or 5 (headers) | GP wavelength normalisation | `libeigen3-dev` | Homebrew `eigen` |

Nothing from CCP4 is needed at run time except the libraries themselves. The
warning `CLIBD not set` that appears when lawless is run outside a CCP4
environment can be ignored.

Get the source:

```bash
git clone https://github.com/aaronfinke/lawless.git
cd lawless
```

## Linux (Ubuntu 24.04)

Everything comes from the distribution, and no CCP4 installation is needed:

```bash
sudo apt install build-essential cmake libboost-dev libeigen3-dev \
    libccp4-dev libmmdb2-dev libclipper-dev libcctbx-dev
cmake --preset release
cmake --build --preset release              # -> build/lawless
sudo cmake --install build                  # -> /usr/local/bin/lawless
```

## macOS

Everything except cctbx comes from Homebrew, and no CCP4 installation is
needed.

1. Install the Homebrew packages:

    ```bash
    brew install cmake boost eigen libomp \
        brewsci/bio/libccp4 brewsci/bio/mmdb2 brewsci/bio/clipper4coot
    ```

    These are found in `/opt/homebrew` with no further setting. `libomp` is
    optional: it is the OpenMP runtime, which Apple's compiler lacks, and
    without it `REFINE PARALLEL` has no effect (CMake warns).

2. Install cctbx in a conda environment. The binary links to `libcctbx` in
   this environment, so keep it.

    ```bash
    conda create -n cctbx -c conda-forge cctbx-base
    ```

3. Build:

    ```bash
    export CCTBX_DIR=~/miniforge3/envs/cctbx    # wherever the env is
    cmake --preset release
    cmake --build --preset release              # -> build/lawless
    cmake --install build --prefix ~/.local     # -> ~/.local/bin/lawless
    ```

### Using a CCP4 installation instead

If a [CCP4](https://www.ccp4.ac.uk/download/) installation is present (the
newest `/Applications/ccp4-*` is found automatically, or set `CCP4_DIR`), its
clipper, libccp4 and mmdb2 libraries and its Eigen are used instead of
Homebrew's. CCP4 does not install the clipper, libccp4 and mmdb2 *headers*, so
these still come from the brewsci/bio formulae above, or from the CCP4 source
tarballs at <https://ftp.ccp4.ac.uk/opensource/> (`libccp4-8.0.0.tar.gz`,
`mmdb2-2.0.22.tar.gz` and `clipper-2.1.20201109.tar.gz`), unpacked into one
directory with `CCP4_SRC` set to it. Nothing in them needs to be built. Both
routes give identical output.

## Telling CMake where things are

| variable | default | |
|---|---|---|
| `CCP4_DIR` | `$CCP4`, then the newest `/Applications/ccp4-*` | CCP4 installation, optional |
| `CCP4_SRC` | none | directory containing the unpacked clipper, libccp4 and mmdb2 source tarballs, or a CCP4 source checkout; the only place these headers are looked for outside system paths |
| `CCTBX_DIR` | `$CONDA_PREFIX` | conda environment with `cctbx-base` |

`CCP4_SRC` must be the directory that *contains* the unpacked source trees
(`clipper-*`, `libccp4-*`, `mmdb2-*`): CMake looks one level down for the
headers. `CCP4_DIR` supplies only libraries (from `lib/`) and Eigen; headers
under `$CCP4_DIR/include` are not used for clipper, libccp4 or mmdb2. Libraries
you have built and installed into a prefix of your own are found only if that
prefix is a standard one (`/usr/local`, say) or is given as
`-DCMAKE_PREFIX_PATH=<prefix>`.

Each can be set as an environment variable or as `-D<name>=...` on the `cmake`
command line. Exporting them (in `~/.zshrc`, say) means they survive a deleted
`CMakeCache.txt`. CMake prints every path it used, and stops with a list of
whatever it could not find.

## Build types

The `default` and `release` presets are the same optimised build in `build/`;
a plain `cmake` with no build type gives it too. The `debug` preset builds
unoptimised, with symbols, in `build-debug/`, and runs about 12 times slower.
All of them keep the program's internal consistency checks (`assert`). Each
build also makes `build/aimless` a symlink to `lawless`; `cmake --install`
installs `lawless` only.

## Multiple threads

Scale refinement runs on one thread unless asked otherwise: `REFINE PARALLEL`
uses as many as it judges useful, `REFINE PARALLEL <n>` uses `n`. On a
116-batch Laue dataset, 8 threads halve the run time. Results agree with a
single-threaded run to rounding (about 1e-5 relative), not bit for bit.

## ccp4i interface

`gui/ccp4i/install.sh` adds a lawless task to the classic CCP4 interface
(ccp4i). It installs into `~/.CCP4` only: nothing is written into the CCP4
installation, and CCP4 does not need rebuilding.

```bash
gui/ccp4i/install.sh --pointless ~/pointless/pointless
```

| option | default | |
|---|---|---|
| `--lawless PATH` | `build/lawless` in this tree | lawless executable, stored as an absolute path |
| `--pointless PATH` | `pointless` on ccp4i's PATH | POINTLESS used when "Run POINTLESS first" is ticked |
| `--uninstall` | | removes everything the script installed |

Restart ccp4i. The task is **Scale Laue or Neutron Data (Lawless)** under
*Data Reduction and Analysis*. It runs POINTLESS (optional), then lawless, then
ctruncate on each merged file. See `gui/ccp4i/README.md` in the source tree for
details.
