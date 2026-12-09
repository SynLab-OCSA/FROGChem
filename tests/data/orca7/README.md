ORCA 7.0.0 runs (serial, no `%pal`) of the ORCA inputs in `gaussian_ref/orca/` and `tddft/`,
which were run with ORCA 6.1.1: `tests/unit/test_orca7.py` checks that both parse to the same values.
`g06_h2o_nbo` ran without `NBOEXE`, so it has no NBO section.
