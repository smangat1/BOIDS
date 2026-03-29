# BiodiversityBoids

A real-data predator/prey boids simulation. The world is built live from:
- **GBIF Occurrence API** — species observation records → spawn probability + density zones  
- **OpenStreetMap Overpass API** — habitat polygons (forest, water, grassland, etc.) → terrain grid  
- **Nominatim** — geocodes place candidates for interactive location selection  
- **Open-Meteo + OpenTopodata** — weather + elevation context for seasonal/productivity tuning

Two prey species (Gray Squirrel, Eastern Cottontail) and one predator (Red-tailed Hawk) simulate
cohesion, alignment, separation, predator avoidance, prey pursuit, cover seeking, hunger, stamina,
territory bias, obstacle avoidance, and water attraction — all weighted and terrain-modulated.

---

## Requirements

| Tool | Version |
|------|---------|
| CMake | ≥ 3.20 |
| Ninja | any |
| AppleClang / GCC / MSVC | C++17 |
| vcpkg | latest |

### vcpkg dependencies
```
vcpkg install glfw3 glad curl nlohmann-json
```

---

## Build (macOS Apple Silicon — one-time setup)

```bash
# 1. Clone + bootstrap vcpkg (skip if already done)
git clone https://github.com/microsoft/vcpkg.git ~/vcpkg
~/vcpkg/bootstrap-vcpkg.sh

# 2. Install dependencies
~/vcpkg/vcpkg install glfw3 glad curl nlohmann-json

# 3. Configure + build
cd BOIDS
cmake --preset macos-arm64-vcpkg
cmake --build --preset build -j

# 4. Run
./build/biodiversity_boids
```

## One-click run (macOS)

Double-click [Launch_BiodiversityBoids.command](/Users/samyanmangat/Desktop/BOIDS/Launch_BiodiversityBoids.command) in Finder.

It will:
- configure with the correct macOS preset,
- build the app,
- launch `biodiversity_boids`.

### macOS Intel
```bash
cmake --preset macos-x64-vcpkg
cmake --build --preset build-x64-mac -j
```

### Linux
```bash
cmake --preset linux-x64-vcpkg
cmake --build --preset build-linux -j
```

## GitHub Setup

Initialize the repo locally:

```bash
cd /Users/samyanmangat/Desktop/BOIDS
git init -b main
git add .
git commit -m "Initial import"
```

Then create and push the GitHub remote. If you use GitHub CLI:

```bash
gh repo create BOIDS --private --source=. --remote=origin --push
```

Or create the empty repo on github.com first, then run:

```bash
git remote add origin <YOUR_GITHUB_REPO_URL>
git push -u origin main
```

## GitHub Releases

This repo includes a GitHub Actions release workflow at
[release.yml](/Users/samyanmangat/Desktop/BOIDS/.github/workflows/release.yml).
It builds downloadable macOS zips for Apple Silicon and Intel.

To publish a release:

```bash
git tag v0.1.0
git push origin main --tags
```

That tag triggers a release build and attaches zipped binaries to the GitHub release.
The packaged zip includes a simple launcher:
[Run_Release_BiodiversityBoids.command](/Users/samyanmangat/Desktop/BOIDS/Run_Release_BiodiversityBoids.command)

### Manual (no presets)
```bash
cmake -S . -B build -G Ninja \
  -DCMAKE_TOOLCHAIN_FILE=$HOME/vcpkg/scripts/buildsystems/vcpkg.cmake \
  -DVCPKG_TARGET_TRIPLET=arm64-osx \
  -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

---

## Usage

```
./build/biodiversity_boids [options]

  --place "Name"         Geocode a place (default: Central Park, New York)
  --halfdeg 0.05         Half-size of bbox in degrees (0.01..0.5)
  --speed 40             Initial simulation speed (1..500)
  --seed 12345           Deterministic RNG seed (reproducible runs)
  --max-sim-seconds 900  Auto-exit after N simulated seconds
  --export-csv path.csv  Export telemetry (values + deltas) to CSV
  --export-interval 1.0  CSV sample interval in simulated seconds
  --export-agents        Include per-agent telemetry rows (large files)
  --strict-live          Disable built-in species fallback
  --offline              Cache/local-only mode (no live API requests)
  --online               Re-enable live API requests
  -h / --help            Help

`--place`, `--halfdeg`, and `--speed` now prefill the startup GUI selector.
```

### Examples

```bash
# Central Park, NYC (default)
./build/biodiversity_boids

# Yellowstone ecosystem
./build/biodiversity_boids --place "Yellowstone National Park" --halfdeg 0.15 --speed 50

# Offline mode (uses cache + built-in presets only)
./build/biodiversity_boids --offline

# Strict mode (fail instead of using starter species fallback)
./build/biodiversity_boids --strict-live

# Reproducible 15-minute scripted run + CSV export
./build/biodiversity_boids --place "Central Park, New York" --seed 42 \
  --max-sim-seconds 900 --export-csv cache/exports/central_park.csv --export-interval 1

# High-detail export (adds per-agent rows)
./build/biodiversity_boids --export-csv cache/exports/detail.csv --export-interval 1 --export-agents
```

---

## Controls

| Key | Action |
|-----|--------|
| SPACE | Pause / resume |
| X | Open CSV export save dialog |
| F9 | Return to location selector |
| ESC | Quit |

### Startup GUI selection controls

| Key | Action |
|-----|--------|
| Type text | Edit location query |
| ENTER | Search candidates (or launch selected candidate) |
| F2 | Open Compare Panel (A vs B sequential run) |
| UP / DOWN | Select geocode candidate |
| `[` / `]` | Shrink / expand area (`halfdeg`) |
| `-` / `+` | Decrease / increase initial sim speed |
| `B` | Toggle bbox mode (candidate bbox vs fixed halfdeg) |
| `1..6` | Quick presets (Central Park, Yellowstone, Yosemite, Everglades, Serengeti, Kruger) |
| ESC | Cancel launch |

---

## Terrain colour legend

| Colour | Terrain |
|--------|---------|
| Dark blue | Water |
| Blue-green | Rivers / Streams |
| Dark green | Forest / Wood |
| Bright green | Grassland / Meadow |
| Yellow-brown | Farmland |
| Medium green | Park / Nature reserve |
| Grey | Urban / Industrial |
| Teal | Wetland |
| Lighter overlay | Road |

---

## Agent colours

| Colour | Species |
|--------|---------|
| Bright green dots | Prey A (Gray Squirrel) |
| Yellow-green dots | Prey B (Eastern Cottontail) |
| Red dots (larger) | Predator (Red-tailed Hawk) |

Dots shift **redder** as hunger increases, and become **more transparent** as stamina drops.

---

## Caching

Network data is cached under `cache/osm/`, `cache/elevgrid/`, `cache/weather/`, and `cache/gbif/`.
Startup uses stale-while-revalidate for terrain/elevation/weather:
- cached data is used immediately for fast launch,
- stale cache entries are refreshed in background.

Startup environment fetches (terrain, elevation, weather) are parallelized, and species spawn progressively
as densities arrive (`LOAD` / `SP` indicators in the top bar).

Delete `cache/` to force a full cold fetch.

### CSV telemetry export

Use `--export-csv` to write a time-series CSV with:
- one `global` row per sample,
- one `species` row per species per sample,
- optional `agent` rows per live agent per sample (`--export-agents`),
- value columns and matching `d_*` delta columns (difference from previous row of the same type/species).

You can start export either from CLI (`--export-csv ...`) or in-app during simulation:
- click the `EXPORT CSV` button (top-right), or
- press `X` to open the same save dialog.

This export includes simulation clock, live agent/population counts, predation/detection totals,
demography totals, terrain mix, environmental context, realism benchmark targets, and per-species calibration fields.
It also includes `realism_score` (0..1) from the runtime realism score model.
When `--export-agents` is enabled, rows also include stable `entity_id`, position,
and local terrain context (food/cover/risk/water/human/slope).

### Optional realism overrides (no API needed)

You can provide optional local CSV files under `data/` to override species traits and diet edges.
If these files are missing, the simulator uses built-in heuristics exactly as before.

`data/species_traits.csv` (one row per species you want to override):

```csv
scientific_name,body,activity,mass_kg,target_kills_per_day,base_kill_prob,attack_interval_sec,kill_budget_per_day,chase_fatigue_gain,chase_fatigue_rec,slope_cost,human_avoid,water_cross,prey_mask,prey_min_mass_kg,prey_max_mass_kg
Buteo jamaicensis,aerial,diurnal,1.1,0.8,0.18,80,1.0,0.9,1.2,0.2,0.3,0.95,mammal|bird,0.03,1.1
```

Starter examples are also provided in `data/species_traits.example.csv`.

`body`: `aerial|mammal|reptile|other`  
`activity`: `diurnal|nocturnal|cathemeral`  
`prey_mask`: any combination of `mammal|bird|reptile|other`

Predator control fields (`attack_interval_sec`, `kill_budget_per_day`, `chase_fatigue_*`) are optional.
Habitat movement control fields (`slope_cost`, `human_avoid`, `water_cross`) are also optional.

`data/predator_prey.csv` (restrictive whitelist per predator):

```csv
predator_scientific_name,prey_scientific_name,weight
Procyon lotor,Columba livia,0.15
Procyon lotor,Sciurus carolinensis,0.35
Buteo jamaicensis,Sciurus carolinensis,1.2
```

Starter examples are also provided in `data/predator_prey.example.csv`.

If a predator appears in this file, only listed prey are considered valid for that predator.
`weight` scales preference (`0` blocks, `1` neutral, `>1` preferred).

`data/realism_benchmarks.csv` (scenario-level validation ranges used by runtime realism scoring):

```csv
profile,detect_good_lo,detect_good_hi,detect_soft_lo,detect_soft_hi,kill_good_lo,kill_good_hi,kill_soft_lo,kill_soft_hi,predator_kpd_ref,pop_drift_soft
mixed,0.18,0.60,0.03,0.90,0.03,0.22,0.00,0.40,0.22,0.35
urban,0.10,0.45,0.02,0.75,0.01,0.18,0.00,0.32,0.14,0.48
wetland,0.14,0.56,0.02,0.84,0.02,0.20,0.00,0.34,0.18,0.40
wild,0.20,0.62,0.04,0.90,0.03,0.25,0.00,0.42,0.28,0.30
```

---

## Steering forces (per agent per tick)

| Force | Prey | Predator |
|-------|------|----------|
| Cohesion | ✓ | ✓ (weak) |
| Alignment | ✓ | ✓ (weak) |
| Separation | ✓ | ✓ |
| Predator avoidance | ✓ | — |
| Prey pursuit | — | ✓ (hunger-boosted) |
| Obstacle / water avoidance | ✓ | ✓ |
| Cover seeking | ✓ (threat + tired) | ✓ (tired) |
| Hunger → food seeking | ✓ | ✓ (roam) |
| Territory bias | ✓ | ✓ |
| Water gradient attraction | configurable | weak attract |

Behaviour weights are body-type aware (aerial vs mammal vs reptile) so alignment, inertia,
hazard response, and pursuit differ by morphology instead of only predator/prey role.

Predators are additionally bounded by per-species attack cadence, daily kill-budget credits,
and chase-fatigue recovery, so they do not unrealistically chain-kill at high encounter density.

Terrain interaction now also includes elevation-derived slope cost, human disturbance pressure
(urban/roads), and body-type water-crossing constraints for more realistic spatial movement.

Agents also run a lightweight behaviour state machine (`Forage`, `Rest`, `Transit`, `Hunt`, `Evade`)
so steering weights shift with context instead of remaining static. Predators and home-range pressure
are online-calibrated every 2 simulated hours to keep kill rate and roaming distance near trait targets.
Calibration strength is confidence-aware: species with weaker trait coverage are adjusted more conservatively.

Discovery now computes a trait-coverage confidence score per species and applies a soft minimum threshold
before final selection; low-confidence candidates are only kept when local data is sparse.
The legend and status bar show confidence (`cXX%` / `conf XX%`) to surface model uncertainty.

Movement intelligence now includes:
- social structure styles (`solitary`, `loose`, `flock`, `pack`) that modulate cohesion/alignment/separation,
- memory-guided steering toward remembered food/safe/prey hotspots,
- age classes (juvenile/adult/senior) affecting speed, stamina economics, and behaviour.

Population dynamics now run in a lightweight represented-units model:
- natural mortality (condition + age + crowding sensitive),
- density-limited reproduction with cooldowns,
- carrying-cap constraints per species from startup population plans.

Environmental context is now folded into species parameters each run:
- elevation/relief (slope proxy),
- river/wetness connectivity,
- current weather (temperature, precipitation, wind),
- seasonal productivity factor by latitude and day-of-year.

The app also builds a cached DEM sample grid and renders always-on topographic contour lines
(10 levels when elevation data is available), with adaptive spacing based on local relief.

Population rendering uses weighted agents: one dot can represent multiple individuals.
UI legend shows `p` (represented population) and `a` (simulated agent dots).
Agent rendering now uses directional/state glyphs plus short motion trails for clearer behaviour reading.
Top-bar metrics include `dem +B -D xA` for births, deaths, and fully expired agents in the latest update window.

Predation is diet-gated per predator species (prey type + prey mass envelope), so predators no longer
target every non-predator indiscriminately.

### Time scale reference

The simulation integrates with fixed `simDt = 0.016` seconds per substep (~60 Hz sim clock).
Per rendered frame it advances:

`steps = clamp(timeScale * rawFrameDt / simDt, 1, 60)`

So effective speed is:

`effectiveScale ~= (steps * simDt) / rawFrameDt`

- At stable 60 fps and no clamp, `1x` is about real-time and `40x` is about 40x real-time.
- At lower fps or very high `timeScale`, the `steps <= 60` clamp limits effective speed.
- UI shows both `set` and `eff` values; `*` means clamped.

---

## Troubleshooting

**Overpass returns empty / times out**  
The free Overpass instance can be slow. The sim runs with empty terrain gracefully.
Try a smaller `--halfdeg` value or retry later. The app cycles multiple mirrors.

**Terrain looks stale or miscolored after updates**  
Delete `cache/osm/` (or all `cache/`) to force a fresh terrain pull.  
Recent builds use expanded urban/building extraction and boundary-safe rasterization.

**GBIF returns 0 occurrences**  
If local observations are sparse, species are discovered from broader occurrence facets and then filtered.

**Why birds used to dominate top species**
Raw occurrence counts are observer-biased (especially toward birds). Discovery now applies
class-aware debias weighting plus a soft avian cap during top-species selection, so mammals/reptiles
are represented more consistently when present in the same area.

**Why logs mention `sampled points (cap 300)`**  
The GBIF per-species density query uses a capped sample (`limit=300`) to bound API time and CPU load.
This is a sampling cap for spatial density construction, not a claim that only 300 sightings exist.

**No predators appear in a run**  
The app performs an additional predator-targeted discovery pass and injects one predator species when needed
(disabled in `--strict-live` mode).

**`cmake --preset` not found**  
You need CMake ≥ 3.20. Check with `cmake --version`. Update via `brew upgrade cmake`.

**`ninja: build stopped: subcommand failed`**  
Check the compiler error above it — usually a missing vcpkg package.
Run `~/vcpkg/vcpkg install glfw3 glad curl nlohmann-json` again with the correct triplet.
