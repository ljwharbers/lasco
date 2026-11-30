# helper-sim.R: shared simulated data sets for the test suite (built lazily on first use, then cached).
# sim_small: tumour regime with multiplets; sim_flat: one flat cell type, no events, no multiplets.
# seed 1: the data these tests were written on (see helper-caller.R; in sim_small the allele-error draws shifted).
# Active bindings of lazy_cached() (helper-caller.R, sourced before this file), as the simulations there: a test file or
# parallel worker that does not use them does not build them. simulate_scn() restores the caller's RNG state, so
# building them on first use instead of up front changes no other draw.
lazy_cached("sim_small", function() simulate_scn(n_cells = 160, seed = 1))
lazy_cached("sim_flat", function() simulate_scn(n_cells = 120, seed = 1, multiplet_rate = 0, events = NULL, cell_types = c(normal = 1)))
flat_cells = function(sim) sim$scn$cells$cell[!sim$truth$cells$multiplet & sim$scn$cells$cell_type == "normal"]
clean_cells = function(sim) sim$scn$cells$cell[!sim$truth$cells$multiplet]
