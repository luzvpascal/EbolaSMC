#' @title Log-Likelihood function for the logistic growth case study
#' @description
#' Negative likelihood function for SEIR model, with limited data (e.g. only I)
#' @param parameters vector of parameters, with last parameters the standard deviation for each species
#' @param simulation list like object that contains output_data (output of simulation)
#' @param args a list like object of arguments that includes a boolean include_data_constraints, that indicates if data constraints should be included, and output_data (output of observed data)
#' @return log likelihood of simulation outputs against empirical data if args$include_data_constraints set to TRUE, 0 otherwise.
#' @export
#'
log_likelihood_neg_binomial_seihrd_tti_contacts_suspects <- function (parameters, simulation, args) {
  names_obs_neg_bin <- names(args$output_data$neg_bin) #delta_Du, delta_RH, delta_DH, delta_Idtot
  names_obs_neg_bin_incident <- names(args$output_data$neg_bin_incident) #H, Contacts
  names_obs_gaussian <- names(args$output_data$gaussian) #H RH?

  all_names_states <- names_states("SEIHRD")
  names <- all_names_states$names_tti_contacts_suspects
  all_names <- all_names_states$all_names_tti_contacts_suspects

  names_pars <- names_parameters("SEIHRD")$names_tti_contacts_suspects

  # Negative binomial ####
  parms_rep_rate <- parameters[length(names_pars)+
                                 length(names)+#initial conditions
                                 seq(1,2*length(names_obs_neg_bin),2) #reporting rate delta_Du, delta_RH, delta_DH, delta_Idtot
  ]

  parms_dispersion <- (parameters[length(names_pars)+
                                    length(names)+ #initial conditions
                                    seq(2,2*length(names_obs_neg_bin),2) #dispersion parameter delta_Du, delta_RH, delta_DH, delta_Idtot
  ])


  #compute delta_Du, delta_RH, delta_DH, delta_Idtot
  diff_time <- diff(args$input_data)
  y_data <- data.frame(delta_Du=pmax(1e-6,diff(simulation$y_data$Du)/diff_time))
  y_data$delta_RH <- pmax(1e-6,diff(simulation$y_data$RH)/diff_time)
  y_data$delta_DH <- pmax(1e-6,diff(simulation$y_data$DH)/diff_time)
  y_data$delta_ITtot <- pmax(1e-6,diff(simulation$y_data$ITtot)/diff_time)


  # Negative binomial incident: H ####
  parms_rep_rate_incident <- parameters[length(names_pars)+#9 parameters
                                          length(names)+ #initial conditions
                                          2*length(names_obs_neg_bin)+ #reporting rate delta_Du, delta_RH, delta_DH, delta_Idtot
                                          seq(1,2*length(names_obs_neg_bin_incident),2) #reporting rate H
  ]

  parms_dispersion_incident <- parameters[length(names_pars)+#9 parameters
                                            length(names)+ #initial conditions
                                            2*length(names_obs_neg_bin)+ #reporting rate delta_Du, delta_RH, delta_DH, delta_Idtot
                                            seq(2,2*length(names_obs_neg_bin_incident),2) #dispersion parameter H
  ]


  #get incident data: H
  y_data_incident <- data.frame(simulation$y_data$H,
                                simulation$y_data$Hsuspect,
                                simulation$y_data$Htot,
                                simulation$y_data$Contacts)


  # Gaussian ####
  sigma_log_likelihood <- parameters[seq_along(names_obs_gaussian)+#each species has its own measurement noise
                                       length(names_pars)+#9 parameters
                                       2*length(names_obs_neg_bin)+#4 reporting rate and dispersion parameters
                                       2*length(names_obs_neg_bin_incident)+#2 reporting rate and dispersion parameters for H
                                       length(names)  #initial conditions
  ]

  if (args$include_data_constraints) {
    ## NEG BIN ####
    log_likelihood_neg_bin <- c()
    # names_negbin <- c("delta_Du","delta_RH","delta_DH","delta_Idtot","delta_Idctot")
    names_negbin <- c("delta_Du","delta_RH","delta_DH","delta_ITtot")
    selected_sp_negbin <- which(names_negbin %in% names_obs_neg_bin)
    for (id in seq_along(selected_sp_negbin)){
      sp <- selected_sp_negbin[id]
      indexes_not_NA <- which(!is.na(args$output_data$neg_bin[,id]))

      log_likelihood_neg_bin[id] <- sum(dnbinom(round(args$output_data$neg_bin[indexes_not_NA,id]),
                                                size=parms_dispersion[id],
                                                mu=parms_rep_rate[id]*y_data[indexes_not_NA,sp],
                                                log = TRUE))
    }
    ## NEG BIN ####
    log_likelihood_neg_bin_incident <- c()
    names_negbin_incident <- c("H", "Hsuspect", "Htot", "Contacts")
    selected_sp_negbin_incident <- which(names_negbin_incident %in% names_obs_neg_bin_incident)
    for (id in seq_along(selected_sp_negbin_incident)){
      sp <- selected_sp_negbin_incident[id]
      indexes_not_NA <- which(!is.na(args$output_data$neg_bin_incident[,id]))

      log_likelihood_neg_bin_incident[id] <- sum(dnbinom(round(args$output_data$neg_bin_incident[indexes_not_NA,id]),
                                                         size=parms_dispersion_incident[id],
                                                         mu=parms_rep_rate_incident[id]*y_data_incident[indexes_not_NA,sp],
                                                         log = TRUE))
    }

    ## GAUSSIAN ####
    log_likelihood_gaussian <- c()
    selected_sp_gaussian <- which(all_names %in% names_obs_gaussian)
    for (id in seq_along(selected_sp_gaussian)){
      sp <- selected_sp_gaussian[id]
      log_likelihood_gaussian[id] <- sum(dnorm(simulation$y_data[,sp],
                                               mean=args$output_data$gaussian[,id],
                                               sd = sigma_log_likelihood[id],
                                               log=TRUE))
    }
    return(sum(log_likelihood_neg_bin) +
             sum(log_likelihood_neg_bin_incident) +
             sum(log_likelihood_gaussian))
  } else {
    return(0)
  }
}
