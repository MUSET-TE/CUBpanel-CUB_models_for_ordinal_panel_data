## 01_build_gss_panel.R
## Builds data/gss_eqwlth_panel.csv from the three GSS rotating panels (2006-2014)
## distributed by NORC and packaged in gssr (https://kjhealy.r-universe.dev).
## Output: data/gss_eqwlth_panel.csv (outcome Y = 8 - EQWLTH; 7 = strongest support
## for government reduction of income differences).

## 1. Packages for the GSS extraction (no GitHub, no token needed)
options(repos = c(kjhealy = "https://kjhealy.r-universe.dev",
                  CRAN    = "https://cloud.r-project.org"))
for (p in c("dplyr", "haven", "gssr"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages({ library(dplyr); library(haven); library(gssr) })

## 2. Locate the panel objects in gssr (names differ across gssr versions)
items <- data(package = "gssr")$results[, "Item"]
panel_objs <- grep("panel(06|08|10).*long", items, value = TRUE)
print(panel_objs)
if (length(panel_objs) != 3)
  stop("Expected 3 long-format panel objects (06, 08, 10). Found: ",
       paste(panel_objs, collapse = ", "),
       ". Check data(package = 'gssr') and edit panel_objs by hand.")

## 3. Extract and recode (labels are read as labels, not as factor positions)
need     <- c("firstid", "wave", "year", "eqwlth", "wrkstat", "degree",
              "sex", "race", "cohort")
optional <- c("realinc", "coninc", "mode")

lab <- function(x) tolower(trimws(as.character(
  if (inherits(x, "haven_labelled")) haven::as_factor(x, levels = "labels") else x)))
num <- function(x) {                       # numeric VALUE, never the factor position
  if (inherits(x, "haven_labelled")) return(as.numeric(zap_labels(x)))
  if (is.factor(x) || is.character(x)) {
    v <- suppressWarnings(as.numeric(sub("^\\s*(-?[0-9.]+).*$", "\\1", as.character(x))))
    if (all(!is.na(v[!is.na(x)]))) return(v)
    stop("non-numeric labels; use lab(): ", paste(head(unique(as.character(x)), 8), collapse = " | "))
  }
  as.numeric(x)
}

load_panel <- function(obj) {
  e <- new.env(); data(list = obj, package = "gssr", envir = e); d <- get(obj, envir = e)
  names(d) <- tolower(names(d))
  miss <- setdiff(need, names(d))
  if (length(miss)) stop(obj, ": missing variables ", paste(miss, collapse = ", "))
  d <- as.data.frame(d)[, intersect(c(need, optional), names(d))]
  d$Panel <- sub(".*panel(06|08|10).*", "\\1", obj)
  d
}
raw <- bind_rows(lapply(panel_objs, function(o) {
  d <- load_panel(o); d[] <- lapply(d, function(v) if (is.factor(v) || inherits(v, "haven_labelled")) lab(v) else v); d }))

## --- inspect the labels once: CHECK that eqwlth 1 = government should reduce differences
for (v in c("eqwlth", "degree", "sex", "race", "wrkstat", intersect("mode", names(raw))))
  { cat("\n==", v, "==\n"); print(table(raw[[v]], useNA = "ifany")) }

inc_var  <- if ("realinc" %in% names(raw)) "realinc" else if ("coninc" %in% names(raw)) "coninc" else stop("No income variable")
has_mode <- "mode" %in% names(raw) && any(!is.na(raw$mode))

eq <- num(sub("^\\s*(govt reduce diff|government reduce).*$", "1",
          sub("^\\s*(no govt action|no government action).*$", "7", raw$eqwlth)))
first_obs <- function(x, id) ave(x, id, FUN = function(z) z[which(!is.na(z))[1]])

gss <- raw |>
  mutate(
    Respondent = sprintf("P%s_%s", Panel, num(firstid)),
    Period     = num(wave),
    Year       = num(year),
    Y          = 8 - eq,                                      # 7 = strongest support for redistribution
    LogIncome  = log(num(.data[[inc_var]])),
    Unemployed = as.integer(grepl("unempl", wrkstat)),
    Unemployed = ifelse(is.na(wrkstat), NA, Unemployed),
    LowEduc    = as.integer(grepl("less than|lt high|^high school", degree)),
    Educ       = ifelse(grepl("less than|lt high", degree), 0,
                 ifelse(grepl("^high school", degree), 1,
                 ifelse(grepl("junior|associate", degree), 2,
                 ifelse(grepl("bachelor", degree), 3,
                 ifelse(grepl("graduate", degree), 4, NA))))),
    LowEduc    = ifelse(is.na(degree), NA, LowEduc),
    Female     = as.integer(sex == "female"),
    Black      = as.integer(race == "black"),
    OtherR     = as.integer(race == "other"),
    Cohort     = (num(cohort) - 1950) / 10,                    # decades from 1950
    Phone      = if (has_mode) as.integer(grepl("phone|tel", mode)) else NA_integer_
  ) |>
  mutate(across(c(Female, Black, OtherR, Cohort), ~ first_obs(.x, Respondent))) |>  # time-invariant
  transmute(Respondent, Panel, Period, Year, Y, LogIncome, Unemployed, Educ, LowEduc,
            Female, Black, OtherR, Cohort, Phone,
            P08 = as.integer(Panel == "08"), P10 = as.integer(Panel == "10"),
            Yr2010 = as.integer(Year == 2010), Yr2012 = as.integer(Year == 2012),
            Yr2014 = as.integer(Year == 2014)) |>
  filter(!is.na(Y), is.finite(LogIncome) | is.na(LogIncome)) |>
  arrange(Respondent, Period)

## sanity checks: stop if a coding is implausible
stopifnot(all(gss$Y %in% 1:7), !anyDuplicated(gss[c("Respondent", "Period")]),
          all(gss$Year %in% seq(2006, 2014, 2)),
          median(exp(gss$LogIncome), na.rm = TRUE) > 1000,          # real dollars, not categories
          all(gss$Cohort * 10 + 1950 > 1880 & gss$Cohort * 10 + 1950 < 2000, na.rm = TRUE),
          !anyNA(gss$Educ[!is.na(gss$LowEduc)]),
          mean(gss$LowEduc, na.rm = TRUE) > 0.3)                                    # US: about half have HS or less
summary(gss)

## 4. Panel checks (numbers for Section 6.1 of the article)
cat("Rows:", nrow(gss), " Respondents:", n_distinct(gss$Respondent), "\n")
print(round(100 * prop.table(table(gss$Y)), 1))                 # midpoint heaping at Y = 4
Ti <- table(gss$Respondent); print(table(Ti))                    # distribution of T_i
gaps <- gss |> group_by(Respondent) |> summarise(gap = any(diff(Period) > 1))
cat("Respondents with a missing middle wave:", sum(gaps$gap),
    "-> for them the 'previous answer' is two waves back; consider dropping them.\n")
print(colSums(is.na(gss)))

dir.create("data", showWarnings = FALSE)
write.csv(gss, "data/gss_eqwlth_panel.csv", row.names = FALSE)
cat("MD5:", tools::md5sum("data/gss_eqwlth_panel.csv"), "\n")
