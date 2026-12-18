# Population evolution simulation

Wright-Fisher simulations in R: drift, mutation, bottleneck and selection.

This project builds a haploid Wright-Fisher population step by step to study how **genetic drift**, **mutation**, **changes in population size** and **natural selection** shape genetic diversity. Each part adds one force to the previous model and compares the simulations with the theory seen in a population genetics course.

## The model

- **N haploid individuals**, asexual reproduction, non-overlapping generations.
- Each individual carries **L sites**, each in state **0 or 1** (biallelic model).
- At each generation, every newborn picks its parent at random (probability 1/N) and copies it.
- Diversity is measured as **H = 2p(1 − p)**, averaged over sites.
- Mutation: each site of each newborn flips (0 ↔ 1) with probability **μ**.
- Selection: state 1 gives an advantage **s**. Fitness is w = 1 + s × (number of sites in state 1), and parents are drawn by multinomial sampling with probabilities p_i = (w_i / ⟨w⟩) · x_i.

## Files

| File | Content |
|---|---|
| `Task1.Rmd` | Genetic drift alone |
| `Task2.Rmd` | Drift + neutral mutation |
| `Task3.Rmd` | Varying population size (bottleneck) |
| `Task4.Rmd` | Beneficial mutations (selection) |

Each file contains the code, the figures and the interpretation of the results. Knit it to get the full report.

## Main results

### 1. Genetic drift
- Diversity decays as **H(t) ≈ H₀ e^(−t/N)**: the time scale of drift is N generations.
- A neutral allele fixes with probability equal to its initial frequency: **P_fix = x₀**, whatever N.
- The time to fixation or loss is proportional to N.

### 2. Drift + mutation
- Mutation creates diversity, drift removes it: diversity reaches an equilibrium **H_eq = θ / (1 + 2θ)**, with **θ = 2μN** (ratio of the time scales of drift, N, and mutation, 1/μ).
- The neutral substitution rate is **μ**, independent of N (Nμ new mutations × 1/N chance of fixation): the molecular clock.
- θ is estimated from samples with **Watterson's θ_W** and **Tajima's θ_T**.
- The biallelic model behaves like the infinite alleles model only when θ ≪ 1; otherwise diversity is capped at 1/2.

### 3. Bottleneck
- Population size N = 100 → 10 → 100.
- Diversity drops quickly during the bottleneck (time scale 10 generations) and recovers slowly afterwards (time scale 100 generations).
- In the final sample, θ is lower than expected and **Tajima's D < 0**, the signature of a recent expansion.

### 4. Selection
- Most beneficial mutations are lost while rare; those that pass the establishment frequency 1/(Ns) sweep to fixation in about **(2/s) ln N** generations.
- **Ns** decides who wins: if Ns ≫ 1, P_fix ≈ 2s (Kimura); if Ns ≪ 1, the mutation behaves as neutral (P_fix ≈ 1/N).
- The substitution rate of beneficial mutations is **2Nμs**: unlike neutral mutations, it grows with N.
- With many mutations, beneficial mutations compete (clonal interference) and the rate falls below 2Nμs.


### Context

Project carried out for a population genetics course (Wright-Fisher model, coalescent, mutation–drift balance, selection).

