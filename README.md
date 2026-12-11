# Simulations_EcoEvo

**Amina Mehmood** – MSc Computational Methods in Ecology and Evolution (CMEE),
Imperial College London, 2026–27

Coursework for *Scientific Computing and Simulation for Ecology and Evolution*
(James Rosindell).

## Repository structure

- `code/` – R scripts for all three parts.
- `hpc/` – HPC job scripts (Part 1: `run_script.sh`; Part 3: `run_hgt_hpc.sh`),
  each with three sample output (`.o`) and error (`.e`) files as proof of the runs.
- `results/` – figures, HPC result files and summary data.
- `Coursework_Amina_Mehmood.pdf` – copy of the submitted report (Parts 1–3).

## Requirements

R (tested with R 4.5.2 locally and R 4.5.1 on the HPC). Base R only, no extra packages.

## Quick start: remake every figure

Run from the project root:

    Rscript code/Figure_1.R       # Part 1 figure  -> results/figure_1.pdf (about 5 s)
    Rscript code/Neutral.R        # Part 2 figure  -> results/neutral_model_figure.pdf (under 1 s)
    Rscript code/Test_Neutral.R   # Part 2 unit tests
    Rscript code/HGT_figure.R     # Part 3 figure  -> results/hgt_results.pdf (a few seconds)

No simulations need to be re-run: the HPC results needed by each figure are saved in `results/`.

## Part 1 – Stochastic demographic population model

### Files

- `code/Demographic.R` – the model: parameters, parameter checks and all model
  functions (deterministic and stochastic). Every other script loads it.
- `code/Panel_B_HPC.R` – one HPC job: 40 stochastic runs for each starting size
  (3, 10, 30, 100 adults), 120 time steps each. Saves one `.rda` file per job.
- `hpc/run_script.sh` – the job script submitted to the cluster.
- `hpc/*.e3048681.*`, `hpc/*.o3048681.*` – sample error and output files from
  3 of the 20 jobs.
- `results/panel_b_rda/` – the 20 result files from the HPC (one per job).
- `code/Figure_1.R` – makes the final two-panel figure: simulates Panel a
  locally (including the stretch goal, below) and reads the 20 HPC files for
  Panel b. Saves `results/figure_1.pdf`.

### Workflow

1. **Model** – `Demographic.R` holds the model. Every other script loads it,
   so it is written only once.
2. **Local test** – I ran `Panel_B_HPC.R` on my laptop first (one job,
   40 runs per size) to check it worked before using the cluster.
3. **HPC runs** – I copied `Demographic.R` and `Panel_B_HPC.R` to the Imperial
   cluster and submitted `run_script.sh` as an array job: `qsub -J 1-20 run_script.sh`
   - 20 jobs × 40 runs = 800 runs per starting size, 120 time steps each.
   - Each job uses its job number (`PBS_ARRAY_INDEX`) as its seed, so every job
     gives different results, and each one can be repeated exactly.
   - All 20 `.e` files were empty (no errors). I downloaded the 20 result files
     to `results/panel_b_rda/`.
   - The jobs ran in my home folder. Next time I will run them in `$TMPDIR`
     (fast local storage on the compute node) and copy the results back.
4. **Figure** – `Figure_1.R` runs Panel a locally (seed 2026), reads the 20 HPC
   files, counts how many runs were extinct (population 0) at time step 120, and
   draws both panels.

### Stretch goal: environmental stochasticity in egg survival

The provided model has demographic stochasticity only: each individual's fate is
an independent random draw, so randomness averages out in large populations.
I added `env_stochastic_simulation()` to `Demographic.R`. Each time step draws
one egg survival value for all eggs, so good and bad years affect everyone at
once. The value changes from year to year but averages 0.5, the matrix value.
I used a Beta distribution (it only gives values between 0 and 1) with SD 0.15.
With this SD, most years fall between about 0.2 and 0.8. It is an illustrative
choice, not a measured value; a larger SD would give a larger effect. The value
is capped at 0.9, because eggs that stay eggs (0.1) and eggs that mature cannot
add up to more than 1.

`Figure_1.R` compares 500 runs from 100 adults with and without variable egg
survival, shown as two shaded bands (middle 80% of runs) in Panel a. The effect
was small: runs spread slightly more (SD of log population size at step 24: 0.22
without vs 0.35 with variable egg survival).

**Note:** I did not consider the 10-adult populations because they already show strong
stochasticity from their small size, so adding environmental stochasticity would
make the effect hard to see; in 100-adult populations individual luck averages
out, so any extra spread could be visible.

### How to run

Run from the project root:

    Rscript code/Figure_1.R

or, inside R started in the project root: `source("code/Figure_1.R")`.

To rerun the HPC part, copy `code/Demographic.R` and `code/Panel_B_HPC.R` to
`$HOME/run_files/` on the cluster, then submit `qsub -J 1-20 run_script.sh`.

### Changes made to the provided code

The model code is based on `Demographic.R` provided on Canvas. Changes:

- Added the missing `sum_vect()` function, needed by `survival_maturation()`.
- `rmultinom(n = 11, ...)` → `rmultinom(n = 1, ...)`: the call generated 11
  independent random draws, but the function only returned one, so the other
  10 draws were wasted every time.
- `print()` → `stop()` when transition probabilities add up to more than 1, so the
  code halts instead of continuing with impossible values.
- Removed an `if` block in `stochastic_simulation()` that had no effect (the time
  series is already filled with zeros when it is created).
- Removed `rm(list = ls())`, because it deleted the variables of any script
  that loaded the model.
- Added `stopifnot()` checks on the parameters.
- Added `env_stochastic_simulation()` for the stretch goal.

## Part 2 – Neutral model of an ecological community

### Files

- `code/Neutral.R` – the neutral model: functions, parameters at the top
  (`community_size`, `n_generations`, `speciation_rate`), both starting
  conditions, automatic burn-in (ends when no species from the start is left in
  either run, with warnings if this is not reached), and the two-panel figure.
  Saves `results/neutral_model_figure.pdf`.
- `code/Test_Neutral.R` – unit tests: each function gets an input with a known
  answer and the script stops with an error if the answer is wrong.

### How to run

Run from the project root:

    Rscript code/Neutral.R
    Rscript code/Test_Neutral.R

`Test_Neutral.R` loads `Neutral.R`, so it also remakes the figure (identical,
because the seed is fixed).

## Part 3 – Horizontal gene transfer in a nearly neutral community

### Files

- `code/HGT_hpc.R` – the model (the nearly neutral model of Vila et al. 2019
  plus one HGT step) and one HPC job: one (h, s) combination × 20 replicates.
  Saves `results/hgt_hpc/job_XXX.rds`.
- `hpc/run_hgt_hpc.sh` – array job script (100 jobs). Runs in `$TMPDIR` and
  copies the results back to `$HOME`.
- `hpc/run_hgt_hpc.sh.*139839.*` – sample output and error files.
- `code/HGT_analysis.R` – combines the 100 job files, checks the replicates and
  burn-in, and calculates the responses. Saves `hgt_hpc_runs.csv` and
  `hgt_hpc_series.rds` (used by the figure) and three summary tables
  (`hgt_hpc_summary.csv`, `hgt_hpc_effects.csv`, `hgt_hpc_key_numbers.csv`) that
  give the numbers quoted in the report.
- `code/HGT_figure.R` – makes the five-panel results figure
  (`results/hgt_results.pdf`) from `hgt_hpc_runs.csv` and `hgt_hpc_series.rds`.
- `results/method_diagram.pdf` – the conceptual diagram of the model.

### Design

J = 1000 cells, μ = 0.01, s = 0 (neutral baseline) or 0.1, ten HGT rates
(h = 0 and 0.001–0.5 in 1-2-5 steps), 100 replicates per combination
(2000 simulations). Burn-in of 2J generations, then 4000 generations recorded.
Seed = 300 + combination × 1000 + replicate, so every run can be repeated exactly.

### How to run

Remake the figure from the saved data (no simulation needed):

    Rscript code/HGT_figure.R

Check the model runs on a laptop:

    Rscript code/HGT_hpc.R 1 quick       # one job, a few seconds

Full run on the HPC: copy `code/HGT_hpc.R` and `hpc/run_hgt_hpc.sh` to
`$HOME/run_files/`, submit `qsub -J 1-100 run_hgt_hpc.sh`, copy
`$HOME/run_files/results/hgt_hpc/` back into `results/`, then run
`Rscript code/HGT_analysis.R` and `Rscript code/HGT_figure.R`.

### Data note

The 100 raw job files (`results/hgt_hpc/`, one per HPC job, 29 MB in total) are
not pushed. `HGT_analysis.R` combines them into `results/hgt_hpc_runs.csv` and
`results/hgt_hpc_series.rds`, which hold everything the figure needs, so the
figure can be remade without rerunning the simulations. `hgt_hpc_series.rds` is 28 MB, above the 10 MB guideline; I kept
it because panels a, b, d and e need the time series and final communities.

### Sources

- Coursework brief: `2026_sci_comp_in_E_and_E_coursework_11-15-26.pdf`
- Provided model code: `Demographic.R` (Canvas)
- Model parameters: `matrix_info_for_part_1.pdf`
- HPC instructions: `HPC_use_notes.pdf` and `Practical_1_-_cluster_use_1.pdf`
- Part 3 references: see the report (`Coursework_Amina_Mehmood.pdf`).

---

# Development Diary

## 2026-11-21 20:15

**Recap of 18–20 Nov (written today because I did not push entries on those days):**
- 18 Nov: first successful HPC login.
- 19–20 Nov: learned how matrix population models work and read the provided code.

**Key idea I understood:** both models use the same fixed probabilities. The
deterministic model applies them as exact fractions to the whole population,
like a script. The stochastic model gives each individual its own random chance,
so the outcome changes from year to year even though the probabilities stay the
same.

**Today:**
- Added the parameters and `stopifnot()` checks, so a typing mistake would stop
  the code instead of silently giving wrong results.
- Fixed the code: added `sum_vect`, changed `rmultinom` n=11 to n=1, changed
  `print` to `stop`, and removed an `if` block that did nothing.
- Built Panel A step by step: deterministic lines first, then stochastic.
- My first figure was cluttered (legend on top of the data, too many lines).
  I improved it: legend below the plot, lighter dashed lines, deterministic lines
  drawn on top, 5 runs per colour.

**Seed hacking:** changing the seed changed the stochastic lines a lot, and some
seeds gave much neater figures. I tried several. I asked Claude why and learned
that choosing a seed after seeing the results is called seed hacking. I went
back to 2026, the seed I chose before seeing any results.

**Also noticed:** changing n=11 to n=1 changed my example lines, because n=11
used up more random numbers. Both are statistically the same. I chose n=1
because it is correct (only one draw is needed). I also timed both: the
difference was only a few milliseconds, so speed was not the main reason.

**AI use:** used Claude as a tutor to explain each function line by line and the
idea of seed hacking. I tested things myself in R to check I understood. Claude
also helped me tidy the wording of this README.

**Prediction for Panel b:** I predict that populations starting with fewer
adults have a higher chance of extinction than populations starting with more
adults. Each individual has the same survival chance in both, but in a small
population a few unlucky deaths or failed breeding attempts can remove
everyone. In a large population, good and bad luck almost cancel each other out.

## 2026-11-22 20:15
I ran local test, job 1 and observed 40% of runs starting with 3 adults went extinct.
Claude made me predict before analysing the HPC results and I predicted if My local test (40 runs) gave 40% extinction from 3 adults. With 800 runs per size I expect roughly: 3 adults: 60%, 10 adults: 30%, 30 adults: 10%, 100 adults: 5%. And, the reason might be that big population balances out the luck, lucky and unlucky individuals cancel each other out. A small population doesn’t have enough individuals to do that, so a few unlucky deaths can wipe it out.
After HPC runs these are the results I got. Results (800 runs per size):3 adults: 40.6%, 10: 6.2%, 30: 0.1%,
100: 0%. 
Compared with my prediction: right direction, but extinction fell much faster than I expected. This might be because the larger number of runs produced more possibilities even that the probability fell down to zero in 100 adults population. 
I am still working on my code for right figure generation, that's why I am not comitting any of these today.

## 2026-11-23

**Correction to yesterday:** I wrote that extinction fell fast because more runs
gave more possibilities. That was wrong. More runs only make the estimate more
precise; they do not change the true probability. The real reason: each adult
starts its own family line, and the population only dies out if every line
dies out. If one line dies with chance about 0.74, then N lines all die with
chance about 0.74^N, which gets very small very fast as N grows.

**Figure:** combined Panel a and Panel b into one two-panel figure
(`Figure_1.R`), as the brief asks. Panel b went through several versions:
I added the probability values next to each dot, moved the legends below both
panels so they line up, drew a proper error-bar symbol in the legend, made the
axis titles bold, and labelled both log axes.

**Error bars:** at 100 adults, 0 of 800 runs went extinct, so the standard error
is 0. This does not mean extinction is impossible, only that it is rarer than
about 3 in 800 (rule of three).

**Tidying the repo:** the same code was in `Panel_A.R`, `Panel_B.R` and
`Figure_1.R`. I kept the model in `Demographic.R` and the figure in
`Figure_1.R` only, so each job lives in one place. I moved the old scripts to my
local sandbox, which is not pushed. I removed `rm(list = ls())` from
`Figure_1.R` and tested it in a clean R session (`R --vanilla`,
`source("code/Figure_1.R")`): it rebuilt the figure with no errors.

**HPC working directory:** my jobs ran in `$HOME`, not `$TMPDIR`. James said
this is fine for now, but next time I should `cd $TMPDIR`, `cp` the scripts in,
run there, and `cp` the results back to `$HOME`, because `$TMPDIR` is fast local
storage on the compute node and doesn't overload the shared drive.


**AI use:** Claude explained the q^N idea, the plotting functions (`text`,
`arrows`, `legend`, `par`), `$TMPDIR` and the `.e`/`.o` files, and helped me
check word counts for the caption. I made the design decisions for the figure
myself.

## 2026-11-26

**Started Part 2: neutral model.** The community is one vector. Each entry is
one individual and the number is its species. The community size J never
changes, because every death is followed by one birth.

**How one neutral step works:** one random individual dies (1/J chance each),
another individual (not the dead one) is the parent (1/(J-1) chance each).
The baby copies the parent's species with probability 1 - nu, or becomes a
new species with probability nu. J/2 steps = one generation. 

**My design decisions:**
- New species label = biggest number in the community + 1. A label can be
  reused after its species goes extinct, but this doesn't matter because
  richness and octaves only count species that are present now.
- Panel a needs 201 values (generation 0 plus 200 generations), like the
  121 rows in Part 1.
- Panel b shows the average octaves after burn-in, not one snapshot, because
  the community keeps wobbling around equilibrium.


Few Modifications in Plan: one function to
make any starting community, one step function (death, replacement,
speciation), one generation function, then richness for panel a. I will
choose burn-in by looking at panel a.

Prediction: starting from max richness, richness will fall, because rare
species die out by drift. Starting from min richness, it will rise, because
speciation adds new species. Both should end up wobbling around the same level.


## 2026-11-30

**Finished the pseudocode and made these decisions:**
- A community needs at least 2 individuals.
- Steps per generation = size/2, rounded down. 
- Burn-in comes from where the max-start and min-start richness lines meet,
  times a safety factor. Claude suggested 2; I will test 1, 2 and 3.
- Octaves: no species can have more than J individuals, so I fixed the
  number of bins at floor(log2(J)) + 1. Every octave vector has the same
  length, so I don't need to add extra zeros before averaging.

## 2026-12-02

**Burn-in, final choice:** burn-in ends when no species from the start is
left, in both runs. This replaces the "lines meet × safety factor" plan from
30 Nov. The limitation is that this method cannot find equilibrium when the
speciation rate is very small, so the script gives a warning.

**Other changes:**
- Added a second warning when fewer than 10 generations are left after
  burn-in, because panel b would then be close to a single snapshot.
- Octaves: I kept the log2 rule. I tested it against James's rule (the nth
  octave value counts the species with an abundance greater than or equal to
  2^(n-1) but strictly less than 2^n) and both gave identical octaves.

## 2026-12-03
**Correction to 26 Nov:** I wrote that new species get the label "biggest
number + 1". My final code uses a counter instead: it starts at the biggest
starting label + 1 and goes up by 1 after each speciation (James's idea),
because using max() every step reads the whole community and is slow for big
communities.

**Burn-in methods:** I noticed that my burn-in (generation 97) came much later
than where the two lines in panel a seemed to settle (around generation 20).
I compared my method with the coalescence rule (Rosindell, Wong & Etienne 2008):

- At the default settings, the coalescence rule gave burn-in at generation 42,
  my method at 97.
- My method waits until no original species is left at all. The coalescence
  rule stops when at most one original line that hasn't speciated is left, so
  it always finishes earlier.
- At high speciation rates, the two methods gave almost the same burn-in.
- At low speciation rates, my method was hundreds of generations later, and at
  very low rates it could not find equilibrium at all.
- But, whenever both methods found equilibrium, panel b was almost the same, so my
  method gives a reliable panel b at the default settings.

**Unit tests:** added `code/test_Neutral.R`. It checks each function with
inputs where I know the right answer, many from my own hand examples (the
community of 6, the abundances 3, 2, 8, 1, and the bin edges). All tests passed.

**Part 3:** chose my direction: adding horizontal gene transfer
(HGT) to a nearly neutral model like Vila et al. (2019). I want to know how HGT affects diversity and fitness.
Started my literature review.

**AI use (26 Nov to today):** Claude wrote the burn-in
checks, the unit tests and the figure styling from my pseudocode and decisions.
I tested the code,
checked the results and made the design decisions.

### 2026-12-07 (covers 4–7 Dec)

**Part 3: HGT in a nearly neutral community**
- **Model:** Vila et al. (2019) nearly neutral model plus one HGT step: with probability h, a random cell copies a random donor's fitness (c) but keeps its own type. h = 0 gives Vila's model; s = 0 is the control.
- **Choices:** transfer does not depend on fitness (the copied c can be higher or lower; selection acts afterwards). Copying the whole c assumes fitness differences sit on mobile genes, like a plasmid.
- **Prototypes:** in one community, HGT did not change the number of types. When a fitter and a less fit community were mixed, the less fit one was wiped out without HGT but kept almost half the community with HGT. 
- **Full grid:** 400 runs on my laptop (J = 1000, 4 mutation rates × 5 h values × s = 0 / 0.1, 10 replicates).
- **Results:** the number of types did not change, but fitter types lost their survival advantage at high HGT (p = 0.003); the control stayed flat. HGT works against selection: fitness is shared, so no type keeps the advantage.
- **Decision:** one community as main result; James's stretch goal (types with different HGT ability) as an extension if time allows.
- **Limitations:** whole c is copied, not one gene at a time; mutations are 50/50 up or down.

**AI use:** Claude wrote the prototype and grid scripts and the summary figure. I made the design decisions, ran the full grid, checked the results and decided the direction.

## 8 December 2026

- Made the method diagram, ran a local preview, redesigned the results figure multiple times to find the best one. 
- Preview: number of genotypes unchanged by h; fitness difference between genotypes fell by about two thirds at h = 0.5.
- Set up a working document for Parts 1–3.

**What I learned**
- I noticed that in the preview the number of genotypes stayed at about 24 at every h. HGT doesn't create or remove genotypes: the recipient keeps its own label. What changed was fitness: at h = 0.5 the fitness difference between genotypes fell by about two thirds. Without HGT, a genotype's fitness is fixed by its lineage. With HGT, members of the same genotype end up at different fitness levels.
- At first I assumed that if richness was unchanged, abundances must be too. That's not guaranteed as same number of genotypes can be split evenly or unevenly. So I checked the abundance octaves, and they were unchanged too. HGT changes neither how many genotypes there are nor how common they are.
- James suggested adding a community could be compensated by increasing μ. I noticed that mutation only moves c by ±1, so even a high μ can't make big jumps. HGT can copy a whole fitness gap in one step. That's why, in my two-community pilot, the weaker community only survived with HGT.
- In the control (s = 0), genotypes drift further apart in fitness. With selection, the unfit ones are removed, so the gap starts smaller. HGT narrows it further in both cases.

AI use: Claude helped me write and debug the scripts and arrange my notes. Design and writing are mine.

## 2026-12-09

**What I did today**
- Changed the design after James's feedback: "genotype" became "species" (c is carried by a lineage, so one genotype cannot have different c), added the evolution of mean fitness, and used 10 "h" values instead of 5.
- Chose h values on a log scale (0, 0.001 … 0.5) because measured HGT rates vary over many orders of magnitude (Dimitriu et al. 2019; Alderliesten et al. 2020). I kept 0.5 as the maximum because very high HGT is unrealistic.
- Ran 100 array jobs on the HPC (20 runs each, 2000 simulations: 10 h × 2 s × 100 replicates). The new cluster starts jobs in $HOME, so I followed James's advice from Part 1: run in $TMPDIR and copy the results back.
- Analysed the results and made the final 5-panel figure and the method diagram.
- Pushed the code, the combined results, the job script and sample .o/.e files.

**What I found (selection on, h = 0 vs h = 0.5)**
- Fitness difference between species fell by 69%. 
- The survival advantage of species born fitter fell by 75%.
- Mean fitness still rose, but 10% more slowly.
- The number of species barely changed (46.3 vs 47.0).
- Without selection, HGT still mixed fitness, but nothing else changed.

**What I noticed**
- Selection lowered the fitness difference between species (1.99 → 1.30), but HGT lowered it much more (1.99 → 0.55). 
- At high h the curves meet: HGT leaves little difference for selection to eliminate.
- A clean figure is not hiding data: the controls can go in the text, as long as they are reported.

AI use: I used Claude (Anthropic) as a tutor to explain the HPC steps, check my code and figures, and help me reason about the results. The design decisions, interpretation and writing are mine.

## 2026-12-10 23:30

**What I did today**
- Wrote Part 3 (introduction, methods, captions, discussion), cut it to 1000
  words, put Parts 1–3 into one PDF and submitted it.
- Part 1 stretch goal: added environmental stochasticity in egg survival (one
  shared draw per year). Panel a now compares two bands of 500 runs each.

**What I noticed**
- The stretch goal effect was small: the spread of 100-adult runs grew
  (0.22 → 0.35) but extinction barely changed. Only eggs vary, their average
  stays the same, and later stages buffer a bad year. Five example lines could
  not show this, so I compared two bands instead.
- Fitness differences between species fell even without selection (−72%), so
  the mixing by HGT itself drives the drop.
- Richness barely changed because species in my model are lost to drift, not
  competition, so HGT has little to rescue (unlike Zhu et al. 2024).
- While writing I corrected my own claims: Zhu et al. model many species, not
  two communities; Fan et al. (2018) is a two-genotype model, not Lotka–Volterra;
  and HGT does help weak species, it just does not change overall survival.

**AI use:** Claude helped draft and shorten the text, checked claims against the
papers, wrote the stretch-goal function and band code (I ran it and analyzed the
result). The story for the write-up, and figures and their analysis were all my decisions.

## 2026-12-11 07:45

**Re-checking the stretch goal:** the SD of 0.15 for egg survival was not from
data. It was an illustrative choice: most values fall within 2 SDs of the mean,
so most years lie between about 0.2 and 0.8. With a larger SD (e.g. 0.3) the
Beta distribution becomes U-shaped and most years are extreme. The size of the
effect depends on this choice, so I now say so in the README.

**Updated AI use:** I found and read the papers; Claude double-checked specific claims against them, helped draft and shorten the text, and wrote the stretch-goal function and band code (I ran it and analysed the result). The story of the write-up, the figure designs and the interpretations were my decisions.

