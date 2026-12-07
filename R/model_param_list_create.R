#------------------------------------------------
#' Model Parameter List Creation 
#'
#' \code{model_param_list_create} creates list of model parameters to be used
#' within \code{equilibrium_init_create}
#' 
#' @param eta Death rate for expoential population distribtuion, i.e. 1/Mean Population Age. Default = 0.0001305
#' @param rho Age-dependent biting parameter. Default = 0.85
#' @param a0 Age-dependent biting parameter. Default = 2920
#' @param sigma2 Variance of the log heterogeneity in biting rates. Default = 1.67
#' @param biting_groups Number of fixed biting heterogeneity groups. If NULL
#'   (default) each person's relative biting rate is drawn from a lognormal
#'   with variance of the log \code{sigma2}. If an integer n, as in
#'   malariasimulation each person is put in one of n groups, with the
#'   probabilities of the n-point Gauss-Hermite quadrature of a normal, and
#'   gets that group's relative biting rate. The equilibrium then uses the same
#'   n groups. Newborns keep the biting rate of the person they replace.
#' @param bite_once_a_day If TRUE, as in malariasimulation, only a person's first
#'   infectious bite of a day is drawn for infection, so a person bitten on a
#'   day is infected with probability b however many infectious bites they get.
#'   Later bites still count as bites. Default = FALSE, where every infectious
#'   bite is drawn for.
#' @param max_age Maximum age in days. Default = 100*365
#' @param rA Rate of leaving asymptomatic infection. Default = 0.00512821
#' @param rT Rate of leaving treatment. Default = 0.2
#' @param rD Rate of leaving clinical disease. Default = 0.2
#' @param rU Rate of recovering from subpatent infection. Default = 0.00906627
#' @param rP Rate of leaving prophylaxis. Default = 0.05
#' @param dE Latent period of human infection. Default = 12
#' @param delayGam Lag from parasites to infectious gametocytes. Default = 12.5
#' @param cD Untreated disease contribution to infectiousness. Default = 0.0676909
#' @param cT Treated disease contribution to infectiousness. Default =   0.322 * cD
#' @param cU Subpatent disease contribution to infectiousness. Default = 0.006203
#' @param gamma1 Parameter for infectiousness of state A. Default = 1.82425
#' @param d1 Minimum probability due to maximum immunity. Default = 0.160527
#' @param dID Inverse of decay rate. Default = 3650
#' @param ID0 Scale parameter. Default = 1.577533
#' @param kD Shape parameter. Default = 0.476614
#' @param uD Duration in which immunity is not boosted. Default = 9.44512
#' @param aD Scale parameter relating age to immunity. Default = 8001.99
#' @param fD0 Time-scale at which immunity changes with age. Default = 0.007055
#' @param gammaD Shape parameter relating age to immunity. Default = 4.8183
#' @param alphaA PCR detection probability parameters state A. Default = 0.757
#' @param alphaU PCR detection probability parameters state U. Default = 0.186
#' @param b0 Maximum probability due to no immunity. Default = 0.590076
#' @param b1 Maximum relative reduction due to immunity. Default = 0.5
#' @param dB Inverse of decay rate. Default = 3650
#' @param IB0 Scale parameter. Default = 43.8787
#' @param kB Shape parameter. Default = 2.15506
#' @param uB Duration in which immunity is not boosted. Default = 7.19919
#' @param phi0 Maximum probability due to no immunity. Default = 0.791666
#' @param phi1 Maximum relative reduction due to immunity. Default = 0.000737
#' @param dCA Inverse of decay rate. Default = 10950
#' @param IC0 Scale parameter. Default = 18.02366
#' @param kC Shape parameter. Default = 2.36949
#' @param uCA Duration in which immunity is not boosted. Default = 6.06349
#' @param PM New-born immunity relative to mother. Default = 0.774368
#' @param dCM Inverse of decay rate of maternal immunity. Default = 67.6952
#' @param theta0 Maximum probability that an infection is severe, i.e. with
#'   no severe immunity. Default = 0.0749886
#' @param theta1 Maximum relative reduction in the probability of severe
#'   disease due to immunity. Default = 0.0001191
#' @param dVA Inverse of decay rate of acquired severe immunity (30 years).
#'   Default = 10950
#' @param IV0 Severe immunity scale parameter. Default = 1.09629
#' @param kV Severe immunity shape parameter. Default = 2.00048
#' @param uVA Duration in which severe immunity is not boosted. Default = 11.4321
#' @param fV0 Severe immunity age modifier at birth. Default = 0.141195
#' @param aV Severe immunity age modifier scale. Default = 2493.41
#' @param gammaV Severe immunity age modifier shape. Default = 2.91282
#' @param PVM New-born severe immunity relative to mother. Default = 0.195768
#' @param dVM Inverse of decay rate of maternal severe immunity. Default = 76.8365
#'
#' @details The severe disease parameters follow Griffin JT, Hollingsworth TD,
#'   Reyburn H, Drakeley CJ, Riley EM, Ghani AC. Gradual acquisition of
#'   immunity to severe malaria with increasing exposure. Proc R Soc B
#'   2015;282:20142657 (Table S3). The defaults are the values used in
#'   malariasimulation, which differ slightly from the published medians
#'   (IV0 1.05, kV 1.99, uVA 11.3). fV0, aV and gammaV are not tabulated in
#'   the 2015 paper; they are the fitted values as used in malariasimulation.
#' @param delayMos Extrinsic incubation period. Default = 10
#' @param tau1 Duration of host seeking, assumed to be constant between species. Default = 0.69
#' @param tau2 Duration of mosquito resting after feed. Default = 2.31
#' @param mu0 Daily mortality of adult mosquitos. Default = 0.132
#' @param Q0 Anthrophagy probability. Default = 0.92
#' @param chi Endophily probability. Default = 0.86
#' @param bites_Bed Percentage of bites indoors and in bed. Default = 0.89
#' @param bites_Indoors Percentage of bites indoors . Default = 0.97
#' @param muEL Per capita daily mortality rate of early stage larvae (low density). Default = 0.0338
#' @param muLL Per capita daily mortality rate of late stage larvae (low density). Default = 0.0348
#' @param muPL Per capita daily mortality rate of pupae. Default = 0.249
#' @param dEL Development time of early stage larvae. Default = 6.64
#' @param dLL Development time of late stage larvae. Default = 3.72
#' @param dPL Development time of pupae. Default = 0.643
#' @param gammaL Relative effect of density dependence on late instars relative to early instars. Default = 13.25
#' @param km Seasonal carrying capacity. Default = 11
#' @param cm Seasonal birth rate. Default = 0.05
#' @param betaL Number of eggs laid per day per mosquito. Default = 21.2
#' @param num_int Number of possible interventions. Default = 4
#' @param itn_cov The proportion of people that use an ITN. Default = 0
#' @param irs_cov The proportion of people living in houses that have been sprayed. Default = 0
#' @param ITN_IRS_on Time of ITN and IRS to be activated. Default = -1, i.e. never.
#' @param DY Duration of year (days). Default = 365
#' @param d_ITN0 Probability of dying with an encounter with ITN (max). Default = 0.41
#' @param r_ITN0 Probability of repeating behaviour with ITN (max). Default = 0.56
#' @param r_ITN1 Probability of repeating behaviour with ITN (min). Default = 0.24
#' @param r_IRS0 Probability of repeating behaviour with IRS (min). Default = 0.6
#' @param d_IRS0 Probability of dying with an encounter with IRS (max). Default = 1
#' @param irs_half_life IRS half life. Default =   0.5 * DY
#' @param itn_half_life ITN half life. Default =   2.64 * DY
#' @param IRS_interval How long before IRS is repeated, i.e. when IRS decay = 1. Default =   1 * DY
#' @param ITN_interval How long before ITN is repeated, i.e. when ITN decay = 1.  Default =   3 * DY
#' @param itn_decay_clock How ITN efficacy decays over time in the mosquito model:
#'   "breakpoint" (default, the original behaviour) treats nets as new at each
#'   intervention breakpoint (each year in [pipeline()]), so nets are never more
#'   than a year old; "campaign" ages nets from `itn_campaign_t0` and re-issues
#'   them every `ITN_interval`; "constant" holds efficacy at its mean over a net
#'   life of `ITN_interval`, i.e. the steady state of continuous top-ups. IRS
#'   always resets at each breakpoint.
#' @param itn_campaign_t0 Day (simulation time) of a net campaign, used to anchor the
#'   "campaign" clock. Default = 0
#' 
#' 
#' @export


model_param_list_create <- function(
  # age, heterogeneity in exposure,
  eta = 0.0001305,
  rho = 0.85,
  a0 = 2920,
  sigma2 = 1.67,
  biting_groups = NULL,
  max_age = 100*365,
  #  rate of leaving infection states
  rA = 0.00512821,
  rT = 0.2,
  rD = 0.2,
  rU = 0.00906627,
  rP = 1/25,
  #  human latent period and time lag from asexual parasites to
  dE  = 12,
  delayGam = 12.5,
  # human infectiousness to mosquitoes
  cD  = 0.0676909,
  cT  =  0.322 * cD,
  cU  = 0.006203,
  gamma1  = 1.82425,
  #  Immunity reducing probability of detection
  d1 = 0.160527,
  dID = 3650,
  ID0 = 1.577533,
  kD = 0.476614,
  uD = 9.44512,
  aD = 8001.99,
  fD0 = 0.007055,
  gammaD = 4.8183,
  alphaA = 0.75735,
  alphaU = 0.185624,
  # Immunity reducing probability of infection
  b0 = 0.590076,
  b1 = 0.5,
  dB = 3650,
  IB0 = 43.8787,
  kB = 2.15506,
  uB = 7.19919,
  bite_once_a_day = FALSE,
  # Immunity reducing probability of clinical disease
  phi0 = 0.791666,
  phi1 = 0.000737,
  dCA = 10950,
  IC0 = 18.02366,
  kC = 2.36949,
  uCA = 6.06349,
  PM = 0.774368,
  dCM = 67.6952,
  # Immunity reducing probability of severe disease (Griffin et al. 2015 Proc R Soc B,
  # values as in malariasimulation)
  theta0 = 0.0749886,
  theta1 = 0.0001191,
  dVA = 10950,
  IV0 = 1.09629,
  kV = 2.00048,
  uVA = 11.4321,
  fV0 = 0.141195,
  aV = 2493.41,
  gammaV = 2.91282,
  PVM = 0.195768,
  dVM = 76.8365,
  # entomological parameters
  delayMos = 10,
  tau1 = 0.69,
  tau2 = 2.31,
  mu0 = 0.132,
  Q0 = 0.92,
  chi = 0.86,
  bites_Bed = 0.89,
  bites_Indoors = 0.97,
  # larval parameters daily density dependent mortality rate of egg 
  muEL = 0.0338,
  muLL = 0.0348,
  muPL = 0.249,
  dEL = 6.64,
  dLL = 3.72,
  dPL = 0.643,
  gammaL = 13.25,
  km = 11,
  cm = 0.05,
  betaL = 21.2,
  # intervention parameters
  num_int = 4,
  itn_cov = 0,
  irs_cov = 0,
  ITN_IRS_on = -1,
  DY = 365,
  d_ITN0 = 0.41,
  r_ITN0 = 0.56,
  r_ITN1 = 0.24,
  r_IRS0 = 0.6,
  d_IRS0 = 1,
  irs_half_life =   0.5 * DY,
  itn_half_life =   2.64 * DY,
  IRS_interval =   1 * DY,
  ITN_interval =   3 * DY,
  itn_decay_clock = c("breakpoint", "campaign", "constant"),
  itn_campaign_t0 = 0

){
  
  mp.list <- list()
  
  # duration of year
  mp.list$DY <- DY
  
  # age, heterogeneity in exposure
  mp.list$eta <- eta
  mp.list$rho <- rho
  mp.list$a0 <- a0
  mp.list$sigma2 <- sigma2
  mp.list$max_age <- max_age
  
  # fixed biting heterogeneity groups as in malariasimulation: each group's relative biting rate and the
  # probability of being in it
  if (!is.null(biting_groups)) {
    if (length(biting_groups) != 1 || biting_groups < 1 || biting_groups %% 1 != 0) {
      stop("biting_groups must be NULL or a positive integer")
    }
    h <- statmod::gauss.quad.prob(biting_groups, dist = "normal")
    mp.list$biting_groups <- biting_groups
    mp.list$zeta_groups <- exp(-sigma2/2 + sqrt(sigma2) * h$nodes)
    mp.list$zeta_group_weights <- h$weights
  }
  
  # rate of leaving infection states
  mp.list$rA <- rA
  mp.list$rT <- rT
  mp.list$rD <- rD
  mp.list$rU <- rU
  mp.list$rP <- rP
  
  # human latent period and time lag from asexual parasites to
  # infectiousness
  mp.list$dE <- dE
  mp.list$delayGam <- delayGam
  
  # infectiousness to mosquitoes
  mp.list$cD <- cD
  mp.list$cT <- cT
  mp.list$cU <- cU
  mp.list$gamma1 <- gamma1

  # Immunity reducing probability of detection
  mp.list$d1 <- d1
  mp.list$dID <- dID
  mp.list$ID0 <- ID0
  mp.list$kD <- kD
  mp.list$uD <- uD
  mp.list$aD <- aD
  mp.list$fD0 <- fD0
  mp.list$gammaD <- gammaD
  
  # PCR prevalence parameters
  mp.list$alphaA <- alphaA
  mp.list$alphaU <- alphaU
  
  # anti-infection immunity
  mp.list$b0 <- b0
  mp.list$b1 <- b1
  mp.list$dB <- dB
  mp.list$IB0 <- IB0
  mp.list$kB <- kB
  mp.list$uB <- uB
  mp.list$bite_once_a_day <- bite_once_a_day
  
  # clinical immunity
  mp.list$phi0 <- phi0
  mp.list$phi1 <- phi1
  mp.list$dCA <- dCA
  mp.list$IC0 <- IC0
  mp.list$kC <- kC
  mp.list$uCA <- uCA
  mp.list$PM <- PM
  mp.list$dCM <- dCM
  
  # severe disease immunity
  mp.list$theta0 <- theta0
  mp.list$theta1 <- theta1
  mp.list$dVA <- dVA
  mp.list$IV0 <- IV0
  mp.list$kV <- kV
  mp.list$uVA <- uVA
  mp.list$fV0 <- fV0
  mp.list$aV <- aV
  mp.list$gammaV <- gammaV
  mp.list$PVM <- PVM
  mp.list$dVM <- dVM
  
  # entomological parameters
  mp.list$delayMos <- delayMos
  mp.list$tau1 <- tau1
  mp.list$tau2 <- tau2
  mp.list$mu0 <- mu0
  mp.list$Q0 <- Q0
  mp.list$chi <- chi
  mp.list$bites_Bed <- bites_Bed
  mp.list$bites_Indoors <- bites_Indoors
  mp.list$fv0 <- 1 / (tau1 + tau2)
  mp.list$av0 <- Q0 * mp.list$fv0 # daily feeeding rate on humans
  mp.list$Surv0 <- exp(-mu0 * delayMos) # probability of surviving incubation period
  mp.list$p10 <- exp(-mu0 * tau1)  # probability of surviving one feeding cycle
  mp.list$p2 <- exp(-mu0 * tau2)  # probability of surviving one resting cycle
  
  # larval parameters
  mp.list$muEL <- muEL
  mp.list$muLL <- muLL
  mp.list$muPL <- muPL
  mp.list$dEL <- dEL
  mp.list$dLL <- dLL
  mp.list$dPL <- dPL
  mp.list$gammaL <- gammaL
  mp.list$km <- km
  mp.list$cm <- cm
  mp.list$betaL <- betaL
  # {White et al. 2011 Parasites and Vectors}
  mp.list$eov <- betaL/mu0 * (exp(mu0/mp.list$fv0) - 1)
  mp.list$b_lambda <- (gammaL * muLL/muEL - dEL/dLL + (gammaL - 1) * muLL * dEL)
  mp.list$lambda <- -0.5 * mp.list$b_lambda + sqrt(0.25 * mp.list$b_lambda^2 + gammaL * betaL * muLL * dEL/(2 * muEL * mu0 * dLL * (1 + dPL * muPL)))
  
  # ITN/IRS parameters
  mp.list$num_int <- num_int
  mp.list$itn_cov <- itn_cov
  mp.list$irs_cov <- irs_cov
  mp.list$ITN_IRS_on <- ITN_IRS_on
  mp.list$pop_split <- rep(1/num_int, num_int)
  
  # {No intervention} {ITN only} {IRS only} {Both ITN and IRS}
  mp.list$cov <- c((1 - itn_cov) * (1 - irs_cov), itn_cov * (1 - irs_cov), (1 - itn_cov) * irs_cov, itn_cov * irs_cov)
  mp.list$d_ITN0 <- d_ITN0
  mp.list$r_ITN0 <- r_ITN0
  mp.list$r_ITN1 <- r_ITN1
  mp.list$r_IRS0 <- r_IRS0
  mp.list$d_IRS0 <- d_IRS0
  mp.list$irs_half_life <- irs_half_life
  mp.list$itn_half_life <- itn_half_life 
  mp.list$IRS_interval <- IRS_interval
  mp.list$ITN_interval <- ITN_interval
  itn_decay_clock <- match.arg(itn_decay_clock)
  mp.list$itn_clock_mode <- match(itn_decay_clock, c("breakpoint", "campaign", "constant")) - 1
  mp.list$itn_campaign_t0 <- itn_campaign_t0
  mp.list$irs_loss <- log(2)/mp.list$irs_half_life
  mp.list$itn_loss <- log(2)/mp.list$itn_half_life

  
  return(mp.list)
}