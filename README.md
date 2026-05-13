# Microgrid-Dispatch

Economic and environmental optimization for microgrid dispatch using metaheuristic algorithms.

## Algorithm comparison

The MATLAB entry point is `真正的最小单元 DE/main.m`. It loads the 24-hour microgrid dispatch problem from `data.xlsx`, runs the configured metaheuristic optimizers, plots convergence curves, and selects the dispatch plan with the lowest combined operating and environmental cost.

The current comparison includes DBO and PSO. Both algorithms use the same adapter signature:

```matlab
[bestFitness, bestSolution, Convergence_curve] = Algorithm(SearchAgents_no, Max_iteration, lb, ub, dim, fobj)
```

This means PSO is now directly adapted to the same 144-dimensional dispatch model as DBO: PV, WT, BESS, DE, MT, and Grid variables over 24 hours.
