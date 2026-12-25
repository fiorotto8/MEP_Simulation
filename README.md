# MEP background simulation

This program estimates the background that the MEP detector will see in orbit. MEP is a gas detector
for X-ray polarimetry in 6–35 keV: it measures the track of the electron that an X-ray frees in the gas.
In orbit, cosmic rays, particles from the atmosphere and photons from the sky and the Earth also leave
energy in the gas, and a GAGG scintillator around it (the veto) rejects most of them.

The program, written with Geant4, shoots these particles at a simple model of the detector and saves
every energy deposit in the gas, with position and time, and every energy pulse in the GAGG. There is
no electric field, drift or detector response: these come later, offline, from the saved files.

![Section of the simulated detector](images/geometry.png)

*Section of the detector as Geant4 sees it. The background starts from the dashed sphere.*

## Install

You need Linux with [Docker](https://docs.docker.com/engine/install/ubuntu/) and Git. Geant4 11.4.2 and
ROOT 6.40.02 are inside the Docker image, on Ubuntu 24.04.

1. Get the code:

   ```bash
   git clone https://github.com/fiorotto8/MEP_Simulation.git && cd MEP_Simulation
   ```

2. Build the Docker image, only once. It compiles ROOT and Geant4, so it takes long; the image is 8.4 GB
   and the build needs more space than that.

   ```bash
   docker build -t root-geant4:ubuntu24 .
   ```

3. Install the Python packages for the analysis, outside Docker:

   ```bash
   python3 -m venv .venv && .venv/bin/pip install uproot numpy matplotlib pandas
   ```

## Use

Open the container from the project folder:

```bash
docker run --rm -it --user "$(id -u):$(id -g)" -e HOME=/tmp -e DISPLAY -v /tmp/.X11-unix:/tmp/.X11-unix -v "$PWD:/work" -w /work root-geant4:ubuntu24
```

Inside the container, compile the program, then draw the detector or run the background:

```bash
cmake -S . -B build && cmake --build build -j
./build/gpd3d                          # draw the detector with 20 protons
./build/gpd3d macros/background.mac    # all background components: 22 minutes with 16 threads, 1 GB
```

Outside the container, make the results and the plots, in `output/analysis/`:

```bash
.venv/bin/python analysis.py
.venv/bin/python analysis.py output --band 2 8 --threshold 50   # another energy band or veto threshold [keV]
```

An event is vetoed if the GAGG has more energy than the threshold, 0 by default. For the rates only,
with ROOT and inside the container: `root -l -b -q rates.C`.

### What to change

- **The detector:** `src/GPD3D_DetectorConstruction.cc`, then compile again. The source sphere follows
  the new size by itself.
- **The background:** `macros/background.mac`. Each component is a block like this one:

  ```
  /gpd3d/gen/particle proton
  /gpd3d/gen/spectrum spectra/primaryProtons.csv     # kinetic energy [MeV], intensity [1/(MeV cm² s sr)]
  /gpd3d/gen/thetaMin 0 deg                          # part of the sky, from the zenith
  /gpd3d/gen/thetaMax 114 deg
  /gpd3d/gen/energyMin 0 MeV                         # ignore lower energies
  /analysis/setFileName output/primaryProtons.root   # an existing file is replaced
  /run/beamOn 1000000                                # number of particles
  ```

- **The number of threads:** `/run/numberOfThreads` in the same macro. For a quick test, lower the
  `/run/beamOn` numbers.

## Detector

A simple material budget: only the layers around the gas, all on one axis.

| Layer | Material | Thickness |
| --- | --- | --- |
| Gas | Ar/DME 60/40 at 3 bar | 30 mm, 14.08 mm wide where energy is recorded |
| Window and frame | beryllium, titanium | 0.2 mm, 5.3 mm |
| Gas cell | Macor | 33 mm |
| Under the gas | Timepix3, copper anode, board | 0.7, 0.5, 1.5 mm |
| Veto | GAGG | 10 mm, with a hole for the connector |
| Box | aluminium | walls 5 mm, floor 11 mm, top 12 mm |
| Collimator, 100 mm long | carbon fibre, tungsten | 0.8 mm, 0.2 mm |
| Mirrors | nickel, 11 mm radius | 10 mm |
| Platform and telescope tube | carbon fibre, around the nickel | 10 mm |

The mirrors, their platform and the telescope tube are up to 7.5 m away, but they fill the view of the
collimator. The plate on the mouth of the collimator replaces them: the X-rays that it lets through or
emits reach the gas at the same rate, and the source sphere stays small.

Not included: the electronics box, the other detectors, the spacecraft, and the cosmic X-rays that the
mirrors focus on the detector (0.003 s⁻¹, to be added).

## Simulated background

![Spectra of the simulated background](images/source.png)

*Spectra at the detector. The thick part of each line has the energies that give most of the events in
6–35 keV.*

Ten components, for an equatorial orbit at 600 km and a detector pointing to the zenith. Cosmic
particles arrive from within 114° of the zenith, the Earth's albedo from beyond 114°, secondary
particles from everywhere.

The spectra are those of [Xie et al. 2021](https://arxiv.org/abs/2102.06475), with the three secondary
ones recomputed for the equator from [Mizuno et al. 2004](https://doi.org/10.1086/423801).

## Results

![Energy in the gas](images/gas_spectrum.png)

*Energy left in the gas by each type of particle, before and after the veto.*

![Rate of each component](images/rates.png)

| Rate in 6–35 keV [s⁻¹] | All events | After veto |
| --- | ---: | ---: |
| Cosmic X-rays | (1.53 ± 0.13)×10⁻² | (1.27 ± 0.12)×10⁻² |
| Albedo photons | (6.17 ± 0.66)×10⁻³ | (3.33 ± 0.49)×10⁻³ |
| Albedo neutrons | (3.07 ± 0.22)×10⁻³ | (3.62 ± 0.75)×10⁻⁴ |
| Primary protons | (5.26 ± 0.05)×10⁻¹ | (5.29 ± 0.54)×10⁻³ |
| Primary electrons | (5.04 ± 0.04)×10⁻³ | (3.67 ± 0.37)×10⁻⁵ |
| Primary positrons | (3.92 ± 0.03)×10⁻⁴ | (2.92 ± 0.29)×10⁻⁶ |
| Primary alphas | (9.92 ± 0.09)×10⁻² | (9.29 ± 0.89)×10⁻⁴ |
| Secondary protons | (2.62 ± 0.04)×10⁻¹ | (6.94 ± 0.69)×10⁻³ |
| Secondary electrons | (3.29 ± 0.05)×10⁻¹ | (1.23 ± 0.09)×10⁻² |
| Secondary positrons | 1.08 ± 0.02 | (2.85 ± 0.25)×10⁻² |
| **Total** | **2.32 ± 0.02** | **0.070 ± 0.003** |

The errors are statistical. The veto removes 97% of the background; of what is left, 77% is charged
particles and 23% X-rays. About 28% of it is charged particles that leave through the hole for the
connector, where there is no GAGG. No selection on the shape of the track is applied.

## Output

Every run writes one ROOT file with four trees:

| Tree | One row per | Columns |
| --- | --- | --- |
| `gas` | energy deposit in the gas | `event`, `track`, `parent`, `pdg`, `x_mm`, `y_mm`, `z_mm`, `time_ns`, `edep_keV`, `kinetic_keV` (before the step) |
| `gagg` | energy pulse in the GAGG | `event`, `part` (0 wall, 1 cap), `time_ns`, `edep_keV` |
| `events` | event with energy in the gas | `event`, `primary_MeV`; energy `_keV` and time of the first deposit `_ns` (−1 if none) of `gas`, `wall` and `cap`; `start_x_mm`…, `dir_x`… of the primary |
| `run` | file | source settings, `generated`, `rate_per_s`, `time_s`; gas composition, density, pressure, temperature and limits of the active volume; `geometry` (every volume), `commands` (the whole macro, with seeds), `geant4` version |

- `event` links the trees within a file. Each event starts at t = 0, when the particle leaves the
  source sphere, and stands for 1/`rate_per_s` seconds in orbit; `time_s` is the total.
- `gagg` also has the events without energy in the gas, for the veto rate and dead time. A pulse
  sums the deposits within 10 ns of its first one, before any scintillation decay time.
- `gas` and `gagg` keep deposits at any time, including radioactive decays much later. The totals
  in `events` stop at 1 ms.
- In the gas, steps are at most 50 µm, below the 55 µm pixel, and secondary electrons are followed
  down to about 1 keV.
- A run that stops early leaves a file without trees.

To read it in Python:

```python
import uproot
file = uproot.open("output/CXB.root")
run = {name: values[0] for name, values in file["run"].arrays(library="np").items()}
gas = file["gas"].arrays(library="pd")
print(run["time_s"], run["gas_z_min_mm"], run["commands"])
```

## Files

| File | Content |
| --- | --- |
| `Dockerfile` | Ubuntu 24.04 with Geant4 and ROOT |
| `main.cc` | Physics list (`Shielding` with polarized Livermore) and start-up |
| `src/GPD3D_DetectorConstruction.cc` | The detector |
| `src/GPD3D_PrimaryGeneratorAction.cc` | The orbital background source |
| `src/GPD3D_GasSD.cc`, `src/GPD3D_GAGGSD.cc` | Energy deposits in the gas, energy pulses in the GAGG |
| `src/GPD3D_EventAction.cc`, `src/GPD3D_RunAction.cc` | ROOT output |
| `macros/background.mac`, `macros/vis.mac` | The background components, the drawing of the detector |
| `spectra/` | Spectra of the background components |
| `analysis.py`, `rates.C` | Results and plots |

The previous version of the simulation is in the branch
[`old-master`](https://github.com/fiorotto8/MEP_Simulation/tree/old-master).
