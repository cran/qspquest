library(qspquest)

model <- compile_model("model one_compartment
time_unit = h
parameters
  cl = 0.3 [L/h] log
  v = 3 [L] log
states
  central = 0 [mg]
dynamics
  d/dt(central) = -cl / v * central
outputs
  cp = central / v [mg/L]
dosing
  central [mg] = 1
end")

q <- function(value, unit) list(value = value, unit = unit)
times <- c(0, 1, 2, 4, 8, 12)
observation_points <- c(
  list(list(time = q(0, "h"), side = "pre")),
  lapply(times, function(t) list(time = q(t, "h"), side = "post"))
)
run <- run_request(
  end = 12, time_unit = "h", observations = observation_points,
  administrations = list(bolus_dose("central", time = 0, amount = 6,
                                    time_unit = "h", amount_unit = "mg"))
)
trajectory <- result_data_frame(simulate_model(model, run))
expected <- ifelse(trajectory$SIDE == "pre", 0, 2 * exp(-0.1 * trajectory$TIME))
stopifnot(identical(head(trajectory$SIDE, 2), c("pre", "post")),
          all(trajectory$UNIT == "mg/L"),
          max(abs(trajectory$VALUE - expected)) < 1e-6)
trajectory

csv <- tempfile(fileext = ".csv")
writeLines(c(
  "ID,TIME,EVID,CMT,AMT,MDV,DV",
  "001,0,1,1,6,1,NA",
  "001,0,0,2,0,0,2.00",
  "001,1,0,2,0,0,1.66",
  "001,2,0,2,0,0,1.31",
  "001,4,0,2,0,0,0.91",
  "001,8,0,2,0,0,0.39",
  "001,12,0,2,0,0,0.19"
), csv)
records <- read.csv(csv, colClasses = c(ID = "character"))
unlink(csv)

dataset <- nonmem_requests(
  records, run_request(end = 12, time_unit = "h"),
  compartments = c("1" = "central"), time_unit = "h", amount_unit = "mg",
  observation_side = "post"
)

template <- individual_fit_request(
  bounds = list(list(parameter = "cl", lower = q(0.05, "L/h"),
                     upper = q(1.2, "L/h"))),
  derivative_absolute_tolerances = list(cl = list(central = q(1e-9, "mg.h/L")))
)
endpoints <- list("2" = list(
  output = "cp", value_unit = "mg/L",
  error = list(additive_sd = q(0.05, "mg/L"), proportional_sd = 0)
))
prepared <- individual_fit_data_requests(dataset, template, endpoints)
fitted <- fit_individual_data(model, prepared)
estimates <- fit_parameter_data_frame(fitted)
estimates
stopifnot(all(estimates$STATUS == "converged"),
          abs(estimates$ESTIMATE - 0.6) < 0.03)
predictions <- fit_observation_data_frame(model, fitted)
stopifnot(isTRUE(all.equal(predictions$SOURCE_ROW, 2:7)),
          all(predictions$DV_UNIT == predictions$PRED_UNIT),
          all(is.finite(predictions$RESID)))
predictions[c("ID", "SOURCE_ROW", "TIME", "DV", "PRED", "RESID")]

# Outside an interactive session, draw to a null device so no file is written.
if (!interactive()) pdf(NULL)
limits <- range(c(predictions$PRED, predictions$DV))
plot(predictions$PRED, predictions$DV, pch = 19, asp = 1,
     xlim = limits, ylim = limits,
     xlab = "Predicted concentration (mg/L)",
     ylab = "Observed concentration (mg/L)")
abline(0, 1, lty = 2)
if (!interactive()) invisible(dev.off())

