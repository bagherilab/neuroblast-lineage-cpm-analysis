# neuroblast-lineage-cpm-analysis

Simulation setups, analysis and figure code for a cellular Potts model (CPM) of *Drosophila* neuroblast (NB) lineages, accompanying the preprint "A calibrated Cellular Potts Model identifies how rules governing division geometry and size-dependent growth impact *Drosophila* neuroblast lineage morphology".

The model asks what components of NB division establish and maintain the NB's peripheral position in its lineage, what limits the growth of *mud* mutant lineages, and what contributes to the experimentally observed rate of NB adjacency in *mud* mutant lineages. Simulated lineages are compared with segmented images of real ones.

The data (simulation output and segmented images) is on Zenodo: [10.5281/zenodo.25342883](https://doi.org/10.5281/zenodo.25342883).

The model itself is merged into [ARCADE](https://github.com/bagherilab/ARCADE), an agent-based modeling framework.

## Installation

First get the code:

```bash
git clone https://github.com/bagherilab/neuroblast-lineage-cpm-analysis.git
cd neuroblast-lineage-cpm-analysis
```

Then choose one of these.

### Option 1: uv

Enough to make the figures. Requires Python 3.11 or newer. [uv](https://docs.astral.sh/uv/) installs the exact package versions used for the paper:

```bash
uv sync
source .venv/bin/activate
```

Running the simulations also needs Java 21 and an ARCADE jar (see [Run the simulations](#run-the-simulations)).

### Option 2: Docker

Includes Python, Java and ARCADE, so nothing else needs installing:

```bash
docker build -t neuroblast-cpm .
docker run --rm -it -v "$PWD/data:/work/data" -v "$PWD/figures:/work/figures" neuroblast-cpm
```

This opens a terminal where you can run the commands below. Skip the steps for building ARCADE, because `ARCADE_JAR` is already set. Data and figures are saved in `data/` and `figures/` on your computer.

Text in the figures looks slightly different, because Docker uses Liberation Sans in place of Arial.

## Make the figures

```bash
python download_data.py      # about 167 MB, into data/
python make_figures.py       # all panels, into figures/
python make_figures.py --only fig2,figS
```

Panels are saved as PNG and SVG. The numbers behind them, including those quoted in the text, go to `figures/statistics.txt`. The panels from the paper are already in `figures/`.

| Figure | Panels made here | Files in `figures/` | Not included |
|---|---|---|---|
| 1 | C, D | `fig1/` | A, B (drawings) |
| 2 | all | `fig2/` | |
| 3 | all | `fig3/` | |
| 4 | all | `fig4/` | |
| 5 | C, D | `fig5/` | A, B (drawings) |
| 6 | all; A is a schematic, not simulation output | `fig6/` | |
| 7 | all | `fig7/` | |
| S1–S3 | all | `figS/` | |

The assembled figures are not included.

## Run the simulations

The setup files are in `simulation_setup_files/`, in one folder per figure. [`simulation_setup_files/README.md`](simulation_setup_files/README.md) explains them, and `simulation_setup_files/simulations.csv` lists every simulation with the panels that use it.

This needs Java 21 and an ARCADE jar, built from the commit below:

```bash
git clone https://github.com/bagherilab/ARCADE.git
cd ARCADE
git checkout 8035a1f2
./gradlew jar                # makes build/libs/arcade-*.jar
```

The paper used commit `a06080dd`, which has the same model code. It was merged as `8035a1f2`.

The downloaded data already includes the results of every simulation, and finished simulations are skipped. To run them yourself, use a separate data folder:

```bash
export ARCADE_JAR=path/to/arcade.jar
export NEUROBLAST_DATA="$PWD/data/my_run"       # all the scripts use this folder

./run_simulations.sh --dry-run                  # list the simulations
./run_simulations.sh --only fig1                # one figure
./run_simulations.sh --parallel 10              # everything

python process_data.py simulations              # measure the results
python download_data.py experimental            # the figures also need the experimental data
python make_figures.py                          # replaces the files in figures/
```

Run `unset NEUROBLAST_DATA` to go back to the paper's data, and set `NEUROBLAST_FIGURES` to save panels in another folder.

There are 38 setups with 50 simulations each. On an Apple silicon Mac most simulations took a little over a minute, and one with a large lineage took six, so expect over a day of computing in total. If a run is stopped, start it again and it will skip the finished setups.

Each simulation has its own random seed, so results can be compared with the paper's files one by one.

## Process the experimental data

To go from the original segmented meshes to the processed lineages:

```bash
python download_data.py raw-experimental    # 314 MB
python process_data.py experimental
```

This matches neuroblasts and progeny to lineages, projects each lineage onto the plane that shows it most widely (the first two principal components of its surface), and measures it. The outline follows the lineage's real, non-convex shape. `analysis/experimental/projection_sides.csv` records which side of the plane each lineage was viewed from in the paper, because that depends on the math library.

## Layout

```
simulation_setup_files/   ARCADE setups and starting cells, by figure
run_simulations.sh        run them
download_data.py          get the paper's data
process_data.py           measure simulations, or process the experimental meshes
make_figures.py           make the panels
analysis/
  simulations.py          read ARCADE output
  metrics.py              measure simulated lineages
  experimental/           from meshes to measured lineages
  data.py                 load processed data
  drawing.py, style.py, stats.py
  plotting/               one file per figure
data/                     described in data/README.md; not in git
figures/                  the panels from the paper
tests/
```

## Tests

```bash
pytest
```

Tests that need the data are skipped until it is downloaded.

## License

MIT. See [LICENSE](LICENSE).

## AI disclosure

Claude (Anthropic) was used to write and reorganize code in this repository.
