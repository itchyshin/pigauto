# Many tests are about the older model. Its deprecation warning is given once in a
# session, so it is marked as given here; test-older-deprecation.R empties the mark.
assign("older_deprecated", TRUE, envir = getFromNamespace(".said", "pigauto"))
