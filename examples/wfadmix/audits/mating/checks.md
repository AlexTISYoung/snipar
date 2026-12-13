# Numerical checks on the mating simulation

[Verification script](verify.py) output from the archived aggregate tables. The first line covers analytic and repeated-meiosis tests. For each suite the numbers below are the largest absolute discrepancy divided by its Monte Carlo standard error across the matching scenarios. They summarize finite-simulation agreement and are not adjusted tests of biological hypotheses.

```text
PASS dense kernel, perfect linkage and scale, repeated meioses and F1 eligibility
primary mixed_minus_prediction max |difference| / MCSE = 1.21
primary target_minus_mixed max |difference| / MCSE = 3.61
primary local_minus_mixed max |difference| / MCSE = 3.54
primary trio_minus_target max |difference| / MCSE = 1.75
primary sib_minus_target max |difference| / MCSE = 1.83
primary chromosome_mse_residual max |difference| / MCSE = 1.33
extended mixed_minus_prediction max |difference| / MCSE = 1.82
extended target_minus_mixed max |difference| / MCSE = 2.76
extended local_minus_mixed max |difference| / MCSE = 2.63
extended trio_minus_target max |difference| / MCSE = 1.93
extended sib_minus_target max |difference| / MCSE = 2.31
extended chromosome_mse_residual max |difference| / MCSE = 1.94
replication mixed_minus_prediction max |difference| / MCSE = 1.53
replication target_minus_mixed max |difference| / MCSE = 1.30
replication local_minus_mixed max |difference| / MCSE = 1.33
replication trio_minus_target max |difference| / MCSE = 1.16
replication sib_minus_target max |difference| / MCSE = 1.95
replication chromosome_mse_residual max |difference| / MCSE = 1.27
```
