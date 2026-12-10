#' @title Differential model for SEIRD with contact tracing, testing and isolation
#' @description
#' Differential model for SEIHR
#' @param t time of prediction
#' @param state named vector of S, E, I, H, R
#' @param pars vector of parameters
#' @return a list object with dS, dE, dI, dR, dD
#' @export
#'

diff_model_seihrd_tti_contacts <- function(t, state, pars){

  with(as.list(c(state, pars)), {

    N <- Su+Eu+Iu+Ru+Du+
      Sc+Ec+Ic+Rc+Dc+
      Id+
      H + RH +DH

    # force of infection
    lambda <- beta_hat*c*(Iu + Ic/2+ Id/2)/N
    lambda_bis <- (1-beta_hat)*c*(Iu+ Ic/2+ Id/2)/N

    lambdaH <- betaH*H/N

    # f <- (k)*(theta*gammaT*Iu)/c*gamma
    # f <- (eta*k)*(theta*gammaT*Iu + chi*gammaT*Ic/2)/N

    f <- eta*theta*gammaT
    # -----------------------
    # unobserved
    # -----------------------

    dSu <- -lambda*Su - lambdaH*Su - f*NCiSu + omega*Sc

    dEu <- lambda*Su + lambdaH*Su - sigma*Eu - f*Eu + lambda/2*Sc

    dIu <- sigma*Eu - (1-theta)*(gamma + f)*Iu - theta*gammaT*Iu

    dRu <- (1-theta)*(1-delta)*gamma*Iu

    dDu <- (1-theta)*delta*gamma*Iu


    # ---------------------------------------
    # contacts isolated (not really isolated)
    # ---------------------------------------

    dSc <- f*NCiSu - omega*Sc - lambda/2*Sc

    dEc <- f*Eu - sigma*Ec

    dIc <- sigma*Ec + (1-theta)*f*Iu  - (1-chi)*gammaD*Ic - chi*gammaT*Ic

    dRc <- (1-chi)*(1-delta)*gammaD*Ic + (1-delta)*gammaD*Id

    dDc <- (1-chi)*delta*gammaD*Ic + delta*gammaD*Id

    # -----------------------
    # cases detected
    # -----------------------

    dId <- theta*gammaT*Iu + chi*gammaT*Ic - (1-phi)*gammaD*Id - phi*gammaH*Id

    # -----------------------
    # Hospital
    # -----------------------

    dH <- phi*gammaH*Id - gammaRH*H

    dRH <- (1-deltaH)*gammaRH*H #we have data

    dDH <- deltaH*gammaRH*H #we have data


    # -----------------------
    # auxiliary variables
    # -----------------------

    dNCiSu <- lambda_bis*Su - lambda*NCiSu - gamma*NCiSu - f*NCiSu

    # dNCiRu <- c*Iu*Ru/N + gamma*Iu - gamma*NCiRu - f*NCiRu

    # -----------------------
    # New vars
    # -----------------------
    # dIdtot <- chi*gammaT*Ic
    dIdtot <- theta*gammaT*Iu + chi*gammaT*Ic

    dContacts <- dSc + dEc + dIc # + dRc


    return(
      list(
        c(
          dSu, dEu, dIu, dRu, dDu,
          dSc, dEc, dIc, dRc, dDc,
          dId,
          dH, dRH, dDH,
          dNCiSu,
          # dNCiRu,
          dIdtot,
          dContacts
        )
      )
    )

  })
}
