#' @title Differential model for SEIRD with contact tracing, testing and isolation
#' @description
#' Differential model for SEIHR
#' @param t time of prediction
#' @param state named vector of S, E, I, H, R
#' @param pars vector of parameters
#' @return a list object with dS, dE, dI, dR, dD
#' @export
#'

diff_model_seihrd_tti_contacts_suspects <- function(t, state, pars){

  with(as.list(c(state, pars)), {

    N <- Su + Eu + Iu + Ru + Du +
      Sc + Ec + Ic + Rc + Dc +
      IT + RT + DT+
      H + HS + HSN + RH + DH


    # force of infection
    lambda <- beta_hat*c*(Iu + Ic)/N #isolation doesnt work
    lambda_bis <- (1-beta_hat)*c*(Iu+ Ic)/N

    H_infectious <- H + HS + IT
    lambdaH <- betaH*H_infectious/N

    #visit probability
    chi_new <- chi

    #hospitalization probability
    phi_tracer <- phi
    phi_new <- phi

    #test probability
    theta_tracer <- theta
    theta_new <- theta

    #tracing rate
    New_cases_id <- theta_new*gammaH*Iu +
      chi_new*gammaH*Ic +
      gammaT*HS

    eta_new <- eta

    f <- (eta_new*k*gammaT*New_cases_id)/N

    Itot <- Iu + Ic + HS + H
    qSu = alert*Itot/N
    # -----------------------
    # unobserved
    # -----------------------

    dSu <- - lambda*Su - lambdaH*Su - f*NCiSu - qSu*gammaH*Su + omega*Sc + gammaT*HSN

    dEu <- lambda*Su + lambdaH*Su + lambda*Sc + lambdaH*Sc - sigma*Eu - f*Eu

    dIu <- sigma*Eu -
      phi_new*gammaH*Iu - #hospitalized in CTE
      theta_new*gammaH*Iu - #tested in transit centre
      (1-delta)*gamma*Iu - #recover
      delta*gamma*Iu - #die
      f*Iu #contact traced

    dRu <- (1-delta)*gamma*Iu

    dDu <- delta*gamma*Iu

    # -----------------------
    # contacts isolated
    # -----------------------

    dSc <- f*NCiSu - omega*Sc - qSu*gammaH*Sc - lambda*Sc - lambdaH*Sc

    dEc <- f*Eu - sigma*Ec

    dIc <- sigma*Ec +
      f*Iu - #contact traced
      chi_new*gammaH*Ic - #hospitalized
      chi_new*gammaH*Ic - #transit centre
      gamma*Ic #recovers or dies


    dRc <- (1-delta)*gamma*Ic

    dDc <- delta*gamma*Ic

    # -----------------------
    # cases detected
    # -----------------------

    dIT <- theta_new*gammaH*Iu + #goes to transit centre to get tested
      chi_new*gammaH*Ic - #goes to transit centre to get tested from the contact list
      gammaT*IT - #positive and goes to the hospital
      gammaD*IT #positive and does not go to the hospital

    dRT <- gammaD*(1-delta)*IT

    dDT <- gammaD*delta*IT

    # -----------------------
    # Hospital
    # -----------------------

    dH <- gammaT*IT + gammaT*HS - gammaRH*H

    # Hospital suspects eventually confirmed
    dHS <- phi_new*gammaH*Iu + chi_new*gammaH*Ic - gammaT*HS - gammaRH*HS

    # Hospital suspects eventually identified as non cas
    dHSN <- qSu*gammaH*Su + qSu*gammaH*Sc - gammaT*HSN


    dRH <- (1-deltaH)*gammaRH*H + (1-deltaH)*gammaRH*HS#we have data

    dDH <- deltaH*gammaRH*H + deltaH*gammaRH*HS  #we have data

    # -----------------------
    # auxiliary variables
    # -----------------------

    dNCiSu <- lambda_bis*Su - (lambda+lambdaH)*NCiSu - gamma*NCiSu - f*NCiSu

    # -----------------------
    # New vars
    # -----------------------

    dITtot <- gammaT*IT + gammaT*HS

    dContacts <- dSc + dEc + dIc

    dHsuspect <- dHS + dHSN

    dHtot <- dH + dHsuspect

    return(
      list(
        c(
          dSu, dEu, dIu, dRu, dDu,
          dSc, dEc, dIc, dRc, dDc,
          dIT, dRT, dDT,
          dH, dHS, dHSN, dRH, dDH,
          dNCiSu,
          dITtot,
          dContacts,
          dHsuspect,
          dHtot
        )
      )
    )
  })
}
