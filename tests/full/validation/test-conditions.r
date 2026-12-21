# (Validation tier. The build tier's tests/full/build/test-conditions.r has the rest.)

# mieco's classed conditions (?mieco_conditions): the classes, their fields,
# and that a caller can handle them by class.

set.seed(7)


#--------------------------------------------------
# What "auto" chose: a message of class mieco_auto, printed to the
# standard output, muffled as any message; said once per call; recorded in
# the history as the value chosen.
#--------------------------------------------------


# The schema: `auto` says what it chooses; "auto" (and NULL) are accepted
# whatever the type.
p <- Filter(function (a) a$name == 'n_folds', mieco_schema('random_forest')$params)[[1L]]
expect_identical(p$default, 'auto')
expect_true(grepl('^`"auto"` uses 5', p$auto))
