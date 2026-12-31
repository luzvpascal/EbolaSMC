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

    names_tti_contacts <- c('beta_hat',
                            'c',
                            'sigma',
                            'delta',
                            'gamma',
                            'gammaD',
                            'gammaT',
                            'theta',
                            'chi',
                            'k',
                            'omega',
                            "eta"
                            )

  return(list(names=names,
              names_vax=names_vax,
              names_tti=names_tti,
              names_tti_contacts=names_tti_contacts))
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

    names_tti <- c("beta", #transimission community
                   "betaH", #transimission hospital
                   "sigma", #incubation time
                   "gamma", #removal community
                   "delta", #CFR community

                   #CT
                   "gammaTest",#detection
                   "gammaD",#death/recovery
                   "gammaTransfer",#transfer

                   #hospital
                   "gammaH",#from the community
                   "alert", #non cas arrival
                   "gammaDischarge", #non cas discharge
                   "gammaTH",#detection in the hospital

                   "deltaH",#CFR hospital

                   "gammaRH" #removed hospital

    )

    names_tti_vax <- c(names_tti,
                       "gammaV",
                       "epsilon_i",
                       "gammaV2",
                       "epsilon_i2")

    names_tti_contacts <- c("beta_hat",
                            "c", #transmission community
                            "betaH", #transmission hospital
                            "epsilon",#reduced transmission for and from contact list

                            "sigma", #incubation time
                            "gamma", #removal community
                            "delta", #CFR community

                            #CT
                            "gammaTest",#detection
                            "gammaTestC",#detection
                            "gammaD",#death/recovery
                            "gammaTransfer",#transfer

                            #hospital
                            "gammaH",#from the community
                            "gammaHC",#from the community
                            "alert", #non cas arrival
                            "gammaDischarge", #non cas discharge
                            "gammaTH",#detection in the hospital

                            "deltaH",#CFR hospital

                            "gammaRH", #removed hospital

                            #contact tracing
                            "eta", #contact tracing rate
                            "omega" #max incubation period


    )


    names_tti_contacts_suspects <- c("beta_hat",
                                     "c", #transmission community
                                     "betaH", #transmission hospital
                                     "epsilon",#reduced transmission for and from contact list

                                     "sigma", #incubation time
                                     "gamma", #removal community
                                     "delta", #CFR community

                                     #CT
                                     "gammaTest",#detection
                                     "theta", #proportion going to the CT
                                     "gammaTestC",#detection
                                     "thetaC", #proportion going to the CT from contacts
                                     "gammaD",#death/recovery
                                     "gammaTransfer",#transfer

                                     #hospital
                                     "gammaH",#from the community
                                     "phi", #proportion going to the hospital
                                     "gammaHC",#from the community
                                     "phiC", #proportion going to the hospital from Contacts
                                     "alert", #non cas arrival
                                     "gammaDischarge", #non cas discharge
                                     "gammaTH",#detection in the hospital

                                     "deltaH",#CFR hospital

                                     "gammaRH", #removed hospital

                                     #contact tracing
                                     "eta", #contact tracing rate
                                     "psi", #proportion of the population traced
                                     "omega" #max incubation period
                                     )

  return(list(names=names,
              names_vax=names_vax,
              names_tti=names_tti,
              names_tti_vax=names_tti_vax,
              names_tti_contacts=names_tti_contacts,
              names_tti_contacts_suspects=names_tti_contacts_suspects))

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
