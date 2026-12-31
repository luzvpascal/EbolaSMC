#' @title Differential model for SEIHR
#' @description
#' Differential model for SEIHR
#' @param parameters a vector of parameters. Here parameters must be input in this order beta, betaH, betaFu, sigma, phi, delta, delta2, gammaH, gammaD, gammaI, gammaIH, gammaDH,gammaFu, S0, E0, I0, H0, F0, R0, sigma_likelihood_S0, sigma_likelihood_E0,sigma_likelihood_I0,sigma_likelihood_H0,sigma_likelihood_F0,sigma_likelihood_R0
#' @param input a vector of inputs (time).
#' @return a data.frame with SEIR projection over time giving by input
#' @export

model_seihrd_tti_vax <- function(parameters, input){

  #define params
  names_params <- names_parameters("SEIHRD")$names_tti_vax
  params <- parameters[seq(length(names_params))]
  names(params) <- names_params

  #define states
  names <- names_states("SEIHRD")$names_tti
  names_vax <- names_states("SEIHRD")$names_tti_vax

  names <- c(names, names_vax)
  initial_state <- parameters[seq_along(names)+length(names_params)]
  names(initial_state) <- names


  #initial conditions
  initial_state["Idtot"] = initial_state["Id"]+
    initial_state["Rd"]+
    initial_state["Dd"]+
    initial_state["H"]+
    initial_state["RH"]+
    initial_state["DH"]

  initial_state["CTEarrivals"] = 0

  initial_state["CTEdischargeNC"] = 0

  initial_state["Hsuspects"] = initial_state["HS"]+initial_state["HSN"]

  initial_state["Htot"] = initial_state["Hsuspects"] + initial_state["H"]

  # Solve
  output <- deSolve::ode(y = initial_state, times = input,
                         func = diff_model_seihrd_tti_vax,
                         parms = params)

  output <- as.data.frame(output)
  output <- output[,-1]
  return(output)
}
