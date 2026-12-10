#' @title Differential model for SEIRD with contact tracing, testing and isolation
#' @description
#' Differential model for SEIHR
#' @param t time of prediction
#' @param state named vector of S, E, I, H, R
#' @param pars vector of parameters
#' @return a list object with dS, dE, dI, dR, dD
#' @export
#'

diff_model_seird_tti_contacts <- function(t, state, pars){

  with(as.list(c(state, pars)), {

    N <- Su+Eu+Iu+Ru+Du+
      Sc+Ec+Ic+Rc+Dc+
      Id

    # force of infection
    lambda <- beta_hat*c*(Iu)/N
    lambda_bis <- (1-beta_hat)*c*(Iu)/N

    # f <- (k)*(theta*gammaT*Iu)/c*gamma
    f <- (k)*(eta*theta*gammaT*Iu)/N

    # f <- eta*theta*gammaT
    # -----------------------
    # unobserved
    # -----------------------

    dSu <- -lambda*Su - f*NCiSu + omega*Sc

    dEu <- lambda*Su - sigma*Eu - f*Eu

    dIu <- sigma*Eu - (1-theta)*(gamma + f)*Iu - theta*gammaT*Iu

    dRu <- (1-theta)*(1-delta)*gamma*Iu #- f*NCiRu + omega*Rc

    dDu <- (1-theta)*delta*gamma*Iu


    # -----------------------
    # contacts isolated
    # -----------------------

    dSc <- f*NCiSu - omega*Sc

    dEc <- f*Eu - sigma*Ec

    dIc <- sigma*Ec + (1-theta)*f*Iu  - (1-chi)*gammaD*Ic - chi*gammaT*Ic

    dRc <- (1-chi)*(1-delta)*gammaD*Ic + (1-delta)*gammaD*Id #+ f*NCiRu - omega*Rc

    dDc <- (1-chi)*delta*gammaD*Ic + delta*gammaD*Id

    # -----------------------
    # cases detected
    # -----------------------

    dId <- theta*gammaT*Iu + chi*gammaT*Ic - gammaD*Id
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
          dNCiSu,
          # dNCiRu,
          dIdtot,
          dContacts
        )
      )
    )

  })
}
