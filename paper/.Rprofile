# Quarto runs R chunks from this folder. Activate the project's renv library
# (one folder up) so the paper uses the same packages as the pipeline.
local({
  owd <- setwd("..")
  on.exit(setwd(owd))
  source("renv/activate.R")
})
