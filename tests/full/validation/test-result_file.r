# write_result() and read_result(): the result of every function, but for the few that hold
# functions (a method's own, and mgcv's model).

source('../schema_probes.r', local = TRUE)
source('../result_file.r', local = TRUE)

held <- c(grep('^match_', names(SCHEMA_PROBES), value = TRUE), 'ord_surface')
held <- setdiff(held, 'match_norm')
result_trips(names(SCHEMA_PROBES), held)
