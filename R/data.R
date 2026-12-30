#' AVONET morphological and ecological trait data for 300 bird species
#'
#' A data frame with 300 rows and 8 columns: 4 continuous morphometric traits
#' and 3 ecological traits (2 categorical, 1 ordinal) for demonstrating
#' mixed-type imputation.  Species names are in the \code{Species_Key}
#' column.  Set \code{rownames(df) <- df$Species_Key; df$Species_Key <- NULL}
#' before passing to \code{\link{preprocess_traits}}.
#'
#' @format A data frame with 300 rows and 8 variables:
#' \describe{
#'   \item{Species_Key}{Character. Species name in BirdTree format (spaces
#'     replaced by underscores).}
#'   \item{Mass}{Numeric. Body mass (grams).}
#'   \item{Beak.Length_Culmen}{Numeric. Beak length from culmen (mm).}
#'   \item{Tarsus.Length}{Numeric. Tarsus length (mm).}
#'   \item{Wing.Length}{Numeric. Wing length (mm).}
#'   \item{Trophic.Level}{Factor. Dietary category: Carnivore, Herbivore,
#'     Omnivore, or Scavenger.}
#'   \item{Primary.Lifestyle}{Factor. Lifestyle category: Aerial, Aquatic,
#'     Generalist, Insessorial, or Terrestrial.}
#'   \item{Migration}{Ordered factor. Migration strategy: Resident < Partial
#'     < Full. One value is missing.}
#' }
#' @source Tobias et al. (2022) AVONET: morphological, ecological and
#'   geographical data for all birds. \emph{Ecology Letters}, 25, 581-597.
#'   Species labels are aligned to the bundled example phylogenies.
"avonet300"


#' Example bird phylogeny for the 300 species in \code{avonet300}
#'
#' An object of class \code{'phylo'} from the \pkg{ape} package. It is
#' posterior sample member 69 from the Hackett-backbone half of BirdTree's
#' 100-tree bird collection, retrieved through the \pkg{megatrees} package
#' and pruned to the 300 species in \code{\link{avonet300}}. The MIT software
#' licence for \pkg{megatrees} does not establish rights for the underlying
#' BirdTree data; see the installed \file{NOTICE}. This object is included for
#' examples, not as an MCC or consensus tree or a recommended tree for
#' substantive analysis.
#'
#' @format An object of class \code{phylo} with 300 tips.
#' @source Example phylogeny drawn from the BirdTree Hackett-backbone
#'   collection. The underlying BirdTree distribution is described by Jetz
#'   et al. (2012); see the installed \file{NOTICE} for data provenance and
#'   reuse information.
#' @references Hackett SJ, Kimball RT, Reddy S, et al. (2008). A phylogenomic
#'   study of birds reveals their evolutionary history. \emph{Science},
#'   320(5884), 1763-1768. \doi{10.1126/science.1157704}.
#' @references Jetz W, Thomas GH, Joy JB, Hartmann K, Mooers AO (2012). The
#'   global diversity of birds in space and time. \emph{Nature}, 491, 444-448.
#'   \doi{10.1038/nature11631}.
"tree300"


#' Full AVONET morphological and ecological trait data for 9,993 bird species
#'
#' The full-scale counterpart to \code{\link{avonet300}}: every bird species
#' for which AVONET3 and the bundled example phylogeny agree on
#' both a species label and a complete set of continuous morphometric
#' measurements. The schema is identical to \code{avonet300} (same trait
#' columns, same factor encodings, same \code{Species_Key} column) so any
#' code that runs on \code{avonet300} runs on \code{avonet_full} with no
#' modification.
#'
#' Native AVONET missingness is kept in the two ecological columns: 4 NAs in
#' \code{Trophic.Level} and 20 NAs in \code{Migration} (\code{avonet300} has one
#' NA, in \code{Migration}). The four continuous columns are complete by construction.
#'
#' Use \code{avonet_full} + \code{\link{tree_full}} to exercise pigauto at
#' real-world scale (the AVONET missingness sweep benchmark uses this
#' dataset). For quick examples or unit tests, prefer the 300-species
#' \code{\link{avonet300}} subset -- it is ~30x smaller and loads instantly.
#'
#' See \code{\link{avonet300}} for the full column schema (same traits and
#' encodings).
#'
#' @format A data frame with 9,993 rows and 8 variables. Columns match
#'   \code{\link{avonet300}}: \code{Species_Key}, \code{Mass},
#'   \code{Beak.Length_Culmen}, \code{Tarsus.Length}, \code{Wing.Length},
#'   \code{Trophic.Level}, \code{Primary.Lifestyle}, \code{Migration}.
#' @source Tobias et al. (2022) AVONET: morphological, ecological and
#'   geographical data for all birds. \emph{Ecology Letters}, 25, 581-597.
#'   Species labels are aligned to the bundled example phylogeny.
#' @seealso \code{\link{avonet300}}, \code{\link{tree_full}}
"avonet_full"


#' Example bird phylogeny for the species in \code{avonet_full}
#'
#' An object of class \code{'phylo'} from the \pkg{ape} package. It is
#' posterior sample member 69 from the Hackett-backbone half of BirdTree's
#' 100-tree bird collection, pruned to the species present in
#' \code{\link{avonet_full}} rather than the 300-species example subset.
#' The MIT software licence for \pkg{megatrees} does not establish rights for
#' the underlying BirdTree data; see the installed \file{NOTICE}. This object
#' is included for examples, not as an MCC or consensus tree or a recommended
#' tree for substantive analysis.
#'
#' Row order in \code{avonet_full} matches tip order in \code{tree_full}:
#' \code{all(avonet_full$Species_Key == tree_full$tip.label)} returns
#' \code{TRUE}.
#'
#' @format An object of class \code{phylo} with 9,993 tips.
#' @source Example phylogeny drawn from the BirdTree Hackett-backbone
#'   collection. The underlying BirdTree distribution is described by Jetz
#'   et al. (2012); see the installed \file{NOTICE} for data provenance and
#'   reuse information.
#' @references Hackett SJ, Kimball RT, Reddy S, et al. (2008). A phylogenomic
#'   study of birds reveals their evolutionary history. \emph{Science},
#'   320(5884), 1763-1768. \doi{10.1126/science.1157704}.
#' @references Jetz W, Thomas GH, Joy JB, Hartmann K, Mooers AO (2012). The
#'   global diversity of birds in space and time. \emph{Nature}, 491, 444-448.
#'   \doi{10.1038/nature11631}.
#' @seealso \code{\link{tree300}}, \code{\link{avonet_full}}
"tree_full"


#' 50 posterior phylogenies for the 300 species in \code{avonet300}
#'
#' A \code{multiPhylo} list of 50 phylogenetic trees sampled from the 100-tree
#' BirdTree bird collection retrieved through \pkg{megatrees}. The collection's
#' first 50 trees use the Ericson backbone and its next 50 use the Hackett
#' backbone. The fixed sample generated with seed 42 contains 28 Ericson and
#' 22 Hackett trees, each pruned to the 300 species in \code{\link{avonet300}}.
#' Topologies and branch lengths vary across this posterior sample. The MIT
#' software licence for \pkg{megatrees} does not establish rights for the
#' underlying BirdTree data; see the installed \file{NOTICE}.
#'
#' Use with \code{\link{multi_impute_trees}} to carry the uncertainty of the tree
#' into a pooled regression.
#'
#' @format An object of class \code{multiPhylo} containing 50 \code{phylo}
#'   objects, each with 300 tips.
#' @source Example phylogenies drawn from the BirdTree collection. The source
#'   collection and its Ericson and Hackett backbones are described by Ericson
#'   et al. (2006),
#'   Hackett et al. (2008), and Jetz et al. (2012).
#' @references Ericson PGP, Anderson CL, Britton T, et al. (2006). Diversification
#'   of Neoaves: integration of molecular sequence data and fossils.
#'   \emph{Biology Letters}, 2(4), 543-547. \doi{10.1098/rsbl.2006.0523}.
#' @references Hackett SJ, Kimball RT, Reddy S, et al. (2008). A phylogenomic
#'   study of birds reveals their evolutionary history. \emph{Science},
#'   320(5884), 1763-1768. \doi{10.1126/science.1157704}.
#' @references Jetz W, Thomas GH, Joy JB, Hartmann K, Mooers AO (2012). The
#'   global diversity of birds in space and time. \emph{Nature}, 491, 444-448.
#'   \doi{10.1038/nature11631}.
#' @seealso \code{\link{tree300}}, \code{\link{avonet300}},
#'   \code{\link{multi_impute_trees}}
"trees300"


#' Simulated multi-observation-per-species CTmax data
#'
#' A simulated dataset mimicking a thermal tolerance study where each species
#' has multiple measurements of critical thermal maximum (CTmax) taken at
#' different acclimation temperatures.  The data-generating process is
#'
#' \deqn{\begin{aligned}
#' &CTmax_{ij} = 38 + phylo_i \\
#' &\quad + 0.50 \times acclim\_temp_{ij} \\
#' &\quad + \epsilon_{ij}
#' \end{aligned}}
#'
#' where \eqn{phylo_i} follows Brownian motion on \code{\link{tree300}},
#' the within-species acclimation response ratio is 0.50, and
#' \eqn{\epsilon_{ij} \sim N(0, 1.5^2)}, where the residual standard
#' deviation is 1.5 degrees Celsius. Thirty percent of species are entirely
#' unobserved (all CTmax values are NA), and an additional 15% of remaining
#' observations are missing at random.
#'
#' Use this dataset with \code{\link{tree300}} to try tables with several rows
#' per species. Pass the trait and the covariate separately:
#' \code{impute(ctmax_sim[c("species", "CTmax")], tree300, species_col = "species", covariates = ctmax_sim["acclim_temp"])}.
#' By default the joint model fits a straight line for the covariate within
#' species, so the rows of a species get different predictions. See
#' \code{\link{impute}}. The repeated-measurements
#' article compares this with an ordinary mixed model.
#'
#' @format A data frame with 1,464 rows and 3 variables:
#' \describe{
#'   \item{species}{Character. Species name matching \code{\link{tree300}} tips.}
#'   \item{acclim_temp}{Numeric. Acclimation temperature (degrees C).
#'     This is an observation-level covariate that varies within species.}
#'   \item{CTmax}{Numeric. Critical thermal maximum (degrees C). Contains
#'     NA values for unobserved species and MCAR missingness.}
#' }
#' @source Simulated.  See \code{data-raw/make_ctmax_sim.R} for the
#'   generation script.
#' @seealso \code{\link{tree300}}, \code{\link{impute}}
"ctmax_sim"

#' Simulated growth rate with four covariates, a peak and an interaction
#'
#' A made-up table for trying the neural network of pigauto. Each of 300 species has one growth rate and four
#' covariates. Growth peaks near 26 degrees C, but only where it rains enough (an interaction), and nitrogen helps up to a point.
#' Elevation does nothing. Only 30% of what the covariates leave unexplained follows the tree. The default of
#' \code{\link{impute}} fits straight lines, so it predicts hidden growth rates poorly here, and \code{gnn = TRUE}
#' predicts them better.
#'
#' No value is missing: hide some growth rates yourself, fill them, and compare. The article
#' "The neural network: should you turn it on?" does this. The data were designed to show a case where the network
#' helps, so they are no evidence that it helps with real data.
#'
#' @format A data frame with 300 rows and 6 variables:
#' \describe{
#'   \item{species}{Character. Species name matching \code{\link{tree300}} tips. The names are those of birds, but all
#'     values are invented.}
#'   \item{growth}{Numeric. Growth rate (arbitrary units, above 0).}
#'   \item{temperature}{Numeric. Temperature (degrees C), 8 to 40.}
#'   \item{rainfall}{Numeric. Rainfall (mm per year), 200 to 2,500.}
#'   \item{nitrogen}{Numeric. Nitrogen in the soil (percent), 0.05 to 1.}
#'   \item{elevation}{Numeric. Elevation (m), 0 to 3,000. It has no effect.}
#' }
#' @source Simulated. See \code{data-raw/make_growth_sim.R} for the script.
#' @seealso \code{\link{tree300}}, \code{\link{impute}}
#' @examples
#' data(growth_sim)
#' plot(growth ~ temperature, data = growth_sim)
"growth_sim"
