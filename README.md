# Fiscal monetary policy in production networks: a semi-static benchmark

This repository contains the seminar version of a New Keynesian production-network model with sectoral fiscal subsidies and a monetary authority. The fiscal authority is a Stackelberg leader and the monetary authority follows a strict inflation mandate.

The repository documents a semi-static impact benchmark calibrated with the 2012 U.S. production-network objects used by Rubbo (2023). It is not the dynamic perfect-foresight Stackelberg model.

## Main question

Does the monetary target that is close to optimal when no sectoral fiscal tool exists remain optimal once the fiscal authority can subsidize sectors?

The benchmark compares:

- `DC^U`: a divine-coincidence index not adjusted for fiscal policy;
- `DC^F`: a fiscally adjusted index, equivalent in this benchmark to imposing a zero output gap;
- `pi^C`: model-consistent consumer-price inflation;
- Ramsey: joint minimization of social welfare loss.

At zero fiscal capacity, `DC^U` and `DC^F` coincide. With positive fiscal capacity in the reported numerical grid, `DC^U` preserves fiscal degrees of freedom and outperforms the zero-output-gap target.

## Repository structure

```text
main.tex                 Seminar paper source (Overleaf-ready)
main.pdf                 Compiled seminar paper
referencias.bib          Bibliography
figuras/                 Ten vector PDF figures used in the paper
replicacao/
  codigo/                R scripts for the model and figures
  dados/entrada/         Rubbo-calibrated R data object
  dados/resultados_precomputados/
                          CSV outputs used to reproduce figures quickly
  LEIA-ME.txt            Detailed replication instructions (Portuguese)
```

## Reproduction

The quick figure reproduction uses the precomputed CSV files:

```powershell
cd replicacao
Rscript run_all.R
```

To resolve the baseline again, install the R packages `Matrix`, `osqp`, and `ggplot2`, then run:

```powershell
$env:RUN_FULL_ESTIMATION='1'
Rscript run_all.R
```

The capacity curve can be recomputed with `FISCAL_SWEEP_SHARES`; see `replicacao/LEIA-ME.txt`.

## Scope and limitation

The shock is persistent, but the benchmark applies the impact equations period by period. Expectations and the accumulated relative-price state are off. Hence, the results are preliminary numerical evidence rather than a solution of the full dynamic rational-expectations model.

## Reference

Rubbo, E. (2023). *Networks, Phillips Curves, and Monetary Policy*. Econometrica, 91(4), 1417--1455.
