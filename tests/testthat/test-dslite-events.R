# Event tables: the EVID/AMT/RATE/CMT columns are sent only when set, and a
# federated fit of the dosed ODE model reproduces the closed-form fit.

NLDS_TEST_MODEL_EV <- '
@fixedEffects begin
    cl    = RealNumber(1.0)
    v     = RealNumber(10.0)
    omega = RealNumber(0.3, scale=:log)
    sigma = RealNumber(0.5, scale=:log)
end

@covariates begin
    t = Covariate()
end

@randomEffects begin
    eta_cl = RandomEffect(LogNormal(0.0, omega); column=:ID)
end

@preDifferentialEquation begin
    cli = cl * eta_cl
end

@DifferentialEquation begin
    D(central) ~ -(cli / v) * central
end

@initialDE begin
    central = 0.0
end

@formulas begin
    conc ~ Normal(central(t) / v, sigma)
end
'

# The fixture with its Dose covariate turned into one bolus row per subject at t = 0.
nlc_events <- function(d) {
  dose <- d[!duplicated(d$ID), ]
  dose$t <- 0
  dose$conc <- NA_real_
  out <- rbind(cbind(dose, EVID = 1L, AMT = dose$Dose, RATE = 0, CMT = 1L),
               cbind(d, EVID = 0L, AMT = 0, RATE = 0, CMT = 1L))
  out[order(out$ID, out$t, -out$EVID), names(out) != "Dose"]
}

test_that("an event-table fit over DSLite matches the closed-form fit", {
  expect_silent(ds_wire_check(call("nolimitsPrepStringDS", "D", "abc", "ID", "t",
                                   "EVID", NULL, NULL, "CMT"),
                              "assign", DSNOLIMITS_ASSIGN))
  nlc_skip_no_julia()

  fit_on <- function(sites, ...) {
    conns <- ds_lite_conns(sites, aggregate = DS_AGG, assign = DS_ASN,
                           options = ds_test_options())
    on.exit(DSI::datashield.logout(conns), add = TRUE)
    ds.nolimitsFit(..., data = "D", model.mode = "string", estimator = "focei",
                   se = FALSE, checks = FALSE, datasources = conns)
  }
  ref <- fit_on(nlc_sites(), NLDS_TEST_MODEL)
  ev <- fit_on(lapply(nlc_sites(), nlc_events), NLDS_TEST_MODEL_EV,
               evid.col = "EVID", amt.col = "AMT", rate.col = "RATE", cmt.col = "CMT")

  expect_equal(ev$loglik, ref$loglik, tolerance = 1e-5)
  expect_equal(ev$theta.natural, ref$theta.natural, tolerance = 1e-3)
})
