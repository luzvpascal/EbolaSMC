#' @title Get names of parameters in model
#' @description
#' Get names of parameters in model
#' @param model_type string describing model type
#' @return Names of parameters
#' @export
#'
names_parameters <- function(model_type){
  if (model_type=="SEIRD"){
    names <- c("beta",
               "sigma",
               "delta",
               "gammaR")
    names_vax <- c("mu",
                   "betaV",
                   "betaI",
                   "betaVV",
                   "deltaV")

    names_tti <- c("beta",
                   "sigma",
                   "delta",
                   "gammaR",
                   "gammaRI",
                   "theta",
                   "eta"
                   )
    # names_tti <- c("beta_hat",
    #                "c",
    #                "sigma",
    #                "delta",
    #                "gammaR",
    #                "gammaD",
    #                "theta",
    #                "eta"
    #                )

  return(list(names=names,
              names_vax=names_vax,
              names_tti=names_tti))
  } else if (model_type=="SEIFRD"){
    names <- c("beta",
               "betaFu",
               "sigma",
               "delta",
               "gammaR",
               "gammaFu")
    names_vax <- c("mu",
                   "betaV",
                   "betaI",
                   "betaVV",
                   "betaFuV",
                   "betaVFu",
                   "betaFuVV",
                   "deltaV")

  return(list(names=names,
              names_vax=names_vax))
  } else if (model_type=="SEIHRD"){
    names <- c("beta",
               "betaH",
               "sigma",
               "phi",
               "gammaH",
               "delta",
               "deltaH",
               "gammaR",
               "gammaRH")

    names_vax <- c("mu",
                   "betaV",
                   "betaI",
                   "betaVV",
                   "betaHV",
                   "betaIH",
                   "betaHVV",
                   "deltaV",
                   "deltaHV")

    names_tti <- c("beta",
                   "betaH",
                   "sigma",
                   "phi",
                   "gammaH",

                   "delta",
                   "deltaH",

                   "gammaR",
                   "gammaRI",
                   "gammaRH",

                   "theta",
                   "eta"
    )

    names_tti_contacts <- c(
      "beta_hat" ,  # transmission probability per contact
      "c",  # average contact rate (contacts per person per day)
      "sigma"    ,  # progression rate from exposed to infectious (1/incubation period)
      "delta"    ,  # case fatality ratio among non-hospitalised infectious individuals
      "gamma"    ,  # recovery/death rate for undetected infectious individuals
      "gammaD"   ,  # removal rate of detected infectious individuals not hospitalised
      "gammaH"   ,  # hospitalisation rate of detected infectious individuals
      "gammaRH"  ,  # recovery/death rate among hospitalised individuals
      "gammaT"   ,  # testing/tracing detection rate
      "theta"    , # probability an undetected infectious individual is identified through testing
      "phi"      , # probability a detected infectious individual is hospitalised
      "chi"      , # contact tracing efficacy (probability traced infectious contacts are detected)
      "deltaH"   , # case fatality ratio among hospitalised individuals
      "k"        , # average number of contacts added to the tracing list per detected case
      "omega"   # rate of leaving the contact list (e.g. 1/21 for 21-day follow-up)
    )
  return(list(names=names,
              names_vax=names_vax,
              names_tti=names_tti,
              names_tti_contacts=names_tti_contacts))

  } else if (model_type=="SEIHFRD"){
    names <- c("beta",
               "betaH",
               "betaFu",
               "sigma",
               "phi",
               "gammaH",
               "delta",
               "deltaH",
               "gammaR",
               "gammaRH",
               "gammaFu"
               )
    names_vax <- c("mu",
                   "betaV",
                   "betaI",
                   "betaVV",
                   "betaHV",
                   "betaIH",
                   "betaHVV",
                   "betaFuV",
                   "betaVFu",
                   "betaFuVV",
                   "deltaV",
                   "deltaHV")

  return(list(names=names,
              names_vax=names_vax))
  }
}
