# Year-by-year (stepwise) min shortfall prioritization with {prioritizr}, 2027-2050.
#
# Usage: Rscript prioritizr_stepwise.R <input_dir> <output_dir> [budget_musd] [weights] [growth] [target] [carry_over] [cost_column]
#   input_dir    folder with planning_units.csv, features.csv and rij.csv
#   output_dir   where the results are written
#   budget_musd  budget received each year, million USD (nominal), default 100
#   weights      "none" or a features.csv column, e.g. "weight_prey" (default none)
#   growth       yearly price growth, default 0.03
#   target       share of each species' range protected by 2030, 2040 and 2050, default 0.3,0.35,0.4
#                (linear ramp between the milestones, flat before 2030)
#   carry_over   TRUE = unspent money moves to the next year (default)
#   cost_column  planning_units cost column, default eas_cost_total
#
# Each year prices rise, then the budget buys parts of watersheds (a share x costs x * the watershed cost and adds x of
# the species' amounts not protected yet) to minimize the weighted shortfall of the species below that year's target.
# Watersheds start with their protected share (perc_gap12 / 100).
# Outputs: min_shortfall_<weights>_years.csv, _purchases.csv, _coverage.csv (milestone years)

library(prioritizr)

# --- arguments ----------------------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("usage: Rscript prioritizr_stepwise.R <input_dir> <output_dir> [budget_musd] [weights] [growth] [target] [carry_over] [cost_column]")
dir_in      <- args[1]
dir_out     <- args[2]
budget_musd <- if (length(args) >= 3) as.numeric(args[3]) else 100
weights_col <- if (length(args) >= 4) args[4] else "none"
growth      <- if (length(args) >= 5) as.numeric(args[5]) else 0.03
targets     <- if (length(args) >= 6) as.numeric(strsplit(args[6], ",")[[1]]) else c(0.3, 0.35, 0.4)
carry_over  <- if (length(args) >= 7) as.logical(args[7]) else TRUE
cost_column <- if (length(args) >= 8) args[8] else "eas_cost_total"

YEARS      <- 2027:2050
BASE_YEAR  <- 2026          # prices in the data are 2026 prices
MILESTONES <- c(2030, 2040, 2050)
EPS        <- 1e-6
GAP        <- 0.001         # solver optimality gap (prioritizr's default is 0.1)

if (length(targets) == 1) targets <- rep(targets, length(MILESTONES))
stopifnot(length(targets) == length(MILESTONES))
dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)

# --- read ---------------------------------------------------------------------------------------------
pu       <- read.csv(file.path(dir_in, "planning_units.csv"), colClasses = c(huc12 = "character"))
features <- read.csv(file.path(dir_in, "features.csv"), stringsAsFactors = FALSE)
rij      <- read.csv(file.path(dir_in, "rij.csv"))

# prioritizr takes the planning unit as the ROW NUMBER of the planning-unit table, so ids must be 1..n in order
pu <- pu[order(pu$id), ]
stopifnot(all(pu$id == seq_len(nrow(pu))), cost_column %in% names(pu))
if (weights_col != "none") stopifnot(weights_col %in% names(features))
w <- if (weights_col == "none") rep(1, nrow(features)) else features[[weights_col]]
names(w) <- features$id

# --- state --------------------------------------------------------------------------------------------
held0   <- pmin(pu$perc_gap12 / 100, 1)   # share of each watershed protected before 2027 (GAP 1 & 2)
frac    <- rep(0, nrow(pu))               # share of each watershed's parcels bought so far (0..1)
price0  <- pu[[cost_column]] / 1e6        # million USD, 2026 prices (the solver needs small numbers)
no_cost <- is.na(price0)                  # watersheds without parcels: cannot be bought
price0[no_cost] <- 0
ma_ha   <- sum(pu$in_ma_ha)
base_ha <- sum(held0 * pu$in_ma_ha)       # land already in GAP 1-2 (ha)

# Each species' amounts are rescaled to sum to 1, so a species counts through the SHARE of its range that is
# protected (not through its size); the feature weights then decide how much each species counts
rij_in <- data.frame(pu = rij$pu, species = rij$species, amount = rij$amount / ave(rij$amount, rij$species, FUN = sum))

# share of each species' range that is protected, given the share held of each watershed (0..1)
range_share <- function(held) {
  got <- tapply(rij_in$amount * held[rij_in$pu], rij_in$species, sum)
  as.numeric(got[as.character(features$id)])
}

# --- year by year -------------------------------------------------------------------------------------
years_out <- list(); purchases <- list(); coverage <- list()
leftover <- 0

for (yr in YEARS) {
  infl      <- (1 + growth)^(yr - BASE_YEAR)
  budget    <- budget_musd + if (carry_over) leftover else 0
  target_yr <- approx(MILESTONES, targets, xout = yr, rule = 2)$y     # linear ramp between the milestones, flat before 2030
  share_now <- range_share(held0 + (1 - held0) * frac)

  rem_cost  <- 1 - frac                       # share of the watershed's parcels still available
  rem_amt   <- (1 - held0) * (1 - frac)       # share of the species' amounts that buying them would still add
  unit_cost <- price0 * infl * rem_cost
  can_buy   <- !no_cost & rem_cost > EPS & rem_amt > EPS
  dfrac     <- rep(0, nrow(pu))               # share of each watershed's parcels bought this year
  spend     <- 0

  if (any(can_buy) && budget > EPS) {
    # What is held already is not part of this year's problem (the objective is additive in the amounts held): the
    # amounts of each watershed are scaled by rem_amt and its cost by rem_cost
    r    <- rij_in; r$amount <- r$amount * rem_amt[r$pu]; r <- r[r$amount > 0, ]
    feat <- features[features$id %in% r$species, c("id", "name")]

    # only species below this year's target take part; the target of each is what it still has to add
    to_add <- pmax(target_yr - share_now, 0)[match(feat$id, features$id)]
    feat   <- feat[to_add > EPS, ]
    to_add <- to_add[to_add > EPS]
    r      <- r[r$species %in% feat$id, ]

    if (nrow(feat) > 0) {
      d <- data.frame(id = pu$id, cost = unit_cost, locked_out = !can_buy)
      p <- problem(d, features = feat, rij = r, cost_column = "cost") |>
        add_min_shortfall_objective(budget) |>
        add_absolute_targets(to_add) |>
        add_proportion_decisions() |>
        add_highs_solver(gap = GAP, verbose = FALSE)
      if (weights_col != "none") p <- add_feature_weights(p, matrix(w[as.character(feat$id)], ncol = 1))
      if (any(d$locked_out)) p <- add_locked_out_constraints(p, "locked_out")   # errors if nothing is locked out
      # Late in a run most watersheds are fully bought and hold no species any more; prioritizr's presolve check
      # flags this as a data limitation and refuses to solve, so the solve is repeated without the check
      s <- tryCatch(solve(p), error = function(e) solve(p, force = TRUE))
      x <- pmin(pmax(s$solution_1, 0), 1)
      x[x < EPS | !can_buy] <- 0
      dfrac <- x * rem_cost
      spend <- sum(unit_cost * x)
    }
  }

  new <- which(dfrac > 0)
  if (length(new)) {
    frac[new] <- pmin(frac[new] + dfrac[new], 1)
    purchases[[length(purchases) + 1]] <- data.frame(
      year = yr, id = pu$id[new], huc12 = pu$huc12[new], name = pu$name[new],
      share_bought = dfrac[new], cost_musd = price0[new] * infl * dfrac[new])
  }
  leftover <- if (carry_over) budget - spend else 0

  # --- results for the year
  share <- range_share(held0 + (1 - held0) * frac)
  met   <- share >= target_yr - EPS
  pct   <- 100 * (base_ha + sum(pu$ha * frac, na.rm = TRUE)) / ma_ha   # % of MA land protected
  years_out[[length(years_out) + 1]] <- data.frame(
    year = yr, target = target_yr, budget_musd = budget, spend_musd = spend,
    n_bought = length(new), n_bought_total = sum(frac > 0), pct_ma_protected = pct,
    species_met = sum(met), mean_range_protected = mean(share))
  if (yr %in% MILESTONES)
    coverage[[length(coverage) + 1]] <- data.frame(
      year = yr, target = target_yr, species = features$id, name = features$name,
      range_protected = share, target_met = met)
  cat(sprintf("%d: spent %.0f of %.0f M$, bought %d (total %d), %.1f%% of MA protected, %d/%d species at %.1f%%\n",
              yr, spend, budget, length(new), sum(frac > 0), pct, sum(met), nrow(features), 100 * target_yr))
}

# --- write --------------------------------------------------------------------------------------------
label <- paste0("min_shortfall_", weights_col)
write.csv(do.call(rbind, years_out), file.path(dir_out, paste0(label, "_years.csv")), row.names = FALSE)
write.csv(if (length(purchases)) do.call(rbind, purchases) else data.frame(),
          file.path(dir_out, paste0(label, "_purchases.csv")), row.names = FALSE)
write.csv(do.call(rbind, coverage), file.path(dir_out, paste0(label, "_coverage.csv")), row.names = FALSE)