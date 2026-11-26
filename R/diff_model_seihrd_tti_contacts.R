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

    N <- Su+Eu+Iu+Ru+ NCiSu +
      Sc+Ec+Ic +
      Id+H +
      Rc+Dc+RH+DH+Du

    # force of infection
    lambda <- beta_hat*c*(Iu)/N
    lambda_bis <- (1-beta_hat)*c*(Iu)/N
    # lambda <- beta_hat*c*(Iu+Ic+Id)/N
    # lambda_bis <- (1-beta_hat)*c*(Iu+Ic+Id)/N

    # contact tracing recruitment hazard
    # m <- 15 #15 visits per day
    # Trac <- 2000
    # Contacts <- Sc+Ec+Ic+1
    # chi <- min(m*Trac, Contacts)/Contacts

    f <- (k)*(theta*gammaT*Iu)/N
    # f <- (k)*(theta*gammaT*Iu+chi*gammaT*Ic)/N


    # -----------------------
    # unobserved
    # -----------------------

    dSu <- -lambda*Su - lambda_bis*Su + omega*Sc + gamma*NCiSu

    dEu <- lambda*Su + lambda*NCiSu - sigma*Eu - f*Eu

    dIu <- sigma*Eu - theta*gammaT*Iu - (1-theta)*gamma*Iu - f*Iu

    dRu <- (1-theta)*(1-delta)*gamma*Iu

    dDu <- (1-theta)*delta*gamma*Iu

    # -----------------------
    # auxiliary variable
    # -----------------------

    dNCiSu <- lambda_bis*Su - lambda*NCiSu - gamma*NCiSu - f*NCiSu

    # -----------------------
    # contacts under follow-up
    # -----------------------

    dSc <- f*NCiSu - omega*Sc

    dEc <- f*Eu - sigma*Ec

    dIc <- sigma*Ec + f*Iu - chi*gammaT*Ic - (1-chi)*gamma*Ic

    dRc <- (1-phi)*(1-delta)*gammaD*Id + (1-chi)*(1-delta)*gamma*Ic

    dDc <- (1-phi)*delta*gammaD*Id + (1-chi)*delta*gamma*Ic

    # -----------------------
    # detected
    # -----------------------

    dId <- theta*gammaT*Iu + chi*gammaT*Ic - phi*gammaH*Id - (1-phi)*gammaD*Id


    dH <- phi*gammaH*Id - gammaRH*H

    dRH <- (1-deltaH)*gammaRH*H

    dDH <- deltaH*gammaRH*H


    # -----------------------
    # New vars
    # -----------------------
    dIdtot <- theta*gammaT*Iu + chi*gammaT*Ic

    dContacts <- dSc + dEc + dIc


    return(
      list(
        c(
          dSu, dEu, dIu, dRu, dDu,
          dSc, dEc, dIc, dRc, dDc,
          dNCiSu,
          dId, dH, dRH, dDH
          ,dIdtot
          ,dContacts
        )
      )
    )

  })
}

# diff_model_seihrd_tti_contacts <- function(t, state, pars){
#
#   with(as.list(c(state, pars)), {
#
#     N <- Su+Eu+Iu+Ru+Du + NCiSu +
#           Sc+Ec+Ic +
#           Rc+Dc +
#           Id+ Idc +
#           H +RH+DH
#
#     # force of infection
#     lambda <- beta_hat*c*(Iu)/N
#     lambda_bis <- (1-beta_hat)*c*(Iu)/N
#     # lambda <- beta_hat*c*(Iu+Ic+Id+Idc)/N
#     # lambda_bis <- (1-beta_hat)*c*(Iu+Ic+Id+Idc)/N
#
#     # contact tracing recruitment hazard
#     # m <- 15 #15 visits per day
#     # Trac <- 2000
#     # Contacts <- Sc+Ec+Ic+1
#     # chi <- min(m*Trac, Contacts)/Contacts
#     # f <- (k)*(theta*gammaT*Iu+chi*gammaT*Ic)/N
#     f <- (k)*(theta*gammaT*Iu)/N
#
#
#     # -----------------------
#     # unobserved
#     # -----------------------
#
#     dSu <- -lambda*Su - lambda_bis*Su + omega*Sc + gamma*NCiSu
#
#     dEu <- lambda*Su + lambda*NCiSu - sigma*Eu - f*Eu
#
#     dIu <- sigma*Eu - theta*gammaT*Iu - (1-theta)*gamma*Iu - f*Iu
#
#     dRu <- (1-theta)*(1-delta)*gamma*Iu + (1-chi)*(1-delta)*gamma*Ic
#
#     dDu <- (1-theta)*delta*gamma*Iu + (1-chi)*delta*gamma*Ic
#
#     # -----------------------
#     # auxiliary variable
#     # -----------------------
#
#     dNCiSu <- lambda_bis*Su - lambda*NCiSu - gamma*NCiSu - f*NCiSu
#
#     # -----------------------
#     # contacts under follow-up
#     # -----------------------
#
#     dSc <- f*NCiSu - omega*Sc
#
#     dEc <- f*Eu - sigma*Ec
#
#     dIc <- sigma*Ec + f*Iu - chi*gammaT*Ic - (1-chi)*gamma*Ic
#
#     # detected people who didnt go to the hospital
#
#     dRc <- (1-phi)*(1-delta)*gammaD*Id + (1-phi)*(1-delta)*gammaD*Idc
#
#     dDc <- (1-phi)*delta*gammaD*Id + (1-phi)*delta*gammaD*Idc
#
#     # -----------------------
#     # detected
#     # -----------------------
#     #id community
#     dId <- theta*gammaT*Iu - phi*gammaH*Id - (1-phi)*gammaD*Id
#
#     #id from list of contacts
#     dIdc <- chi*gammaT*Ic - phi*gammaH*Idc - (1-phi)*gammaD*Idc
#
#
#     # -----------------------
#     # hospital
#     # -----------------------
#
#     dH <- phi*gammaH*Id + phi*gammaH*Idc - gammaRH*H
#
#     dRH <-(1-deltaH)*gammaRH*H
#
#     dDH <-deltaH*gammaRH*H
#
#
#     # -----------------------
#     # New vars
#     # -----------------------
#     dIdtot <- theta*gammaT*Iu
#
#     dIdctot <- chi*gammaT*Ic
#
#     dContacts <- dSc + dEc + dIc
#
#
#     return(
#       list(
#         c(
#           dSu, dEu, dIu, dRu, dDu,
#           dSc, dEc, dIc, dRc, dDc,
#           dNCiSu,
#           dId, dIdc, dH, dRH, dDH
#           ,dIdtot
#           ,dIdctot
#           ,dContacts
#         )
#       )
#     )
#
#   })
# }
