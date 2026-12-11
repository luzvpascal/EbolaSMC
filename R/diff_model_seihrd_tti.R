#' @title Differential model for SEHIRD with contact tracing, testing and isolation
#' @description
#' Differential model for SEIHR
#' @param t time of prediction
#' @param state named vector of S, E, I, H, R
#' @param pars vector of parameters
#' @return a list object with dS, dE, dI, dR, dD
#' @export
#'
diff_model_seihrd_tti <- function(t, state, pars){
  with(as.list(c(state, pars)), {

    N <- Su + Eu + Iu + Ru + Du +
         Id + Rc + Dc +
         H + HS + HSN + RH + DH


    #parameters
    lambda <- beta*(Iu)/N + betaH*(H+HS+Id)/N

    mu <- alert*(Iu+H+HS+Id)/N

    #---------------------
    # Undetected
    #---------------------

    dSu <- - lambda*Su - mu*Su + gammaDischarge*HSN

    dEu <- lambda*Su - sigma*Eu

    dIu <- sigma*Eu - gamma*Iu - gammaTest*Iu - gammaH*Iu

    dRu <- (1-delta)*gamma*Iu

    dDu <- delta*gamma*Iu #we have data about


    #---------------------
    # transfered to CT
    #---------------------
    dId <- gammaTest*Iu - gammaTransfer*Id - gammaD*Id

    #doesnt go to the CTE and dies or recovers in the CT
    dRc <- (1-delta)*gammaD*Id #no data

    dDc <- delta*gammaD*Id #no data


    #---------------------
    # hospital
    #---------------------

    dHSN <- mu*Su - gammaDischarge*HSN

    dHS <- gammaH*Iu - gammaTH*HS

    dH <- gammaTransfer*Id + gammaTH*HS - gammaRH*H

    dRH <- (1-deltaH)*gammaRH*H #we have data

    dDH <- deltaH*gammaRH*H #we have data

    #total detected alive
    dIdtot <- gammaTH*HS + gammaTest*Iu

    dCTEarrivals <-  mu*Su + gammaH*Iu + gammaTransfer*Id

    dCTEdischargeNC <- gammaDischarge*HSN

    dHsuspects <- dHSN + dHS

    dHtot <- dHSN + dHS + dH

    return(list(c(dSu,
                  dEu,
                  dIu,
                  dRu,
                  dDu,

                  dId,

                  dRc,
                  dDc,

                  dH,
                  dHS,
                  dHSN,

                  dRH,
                  dDH,

                  dIdtot,

                  dCTEarrivals,

                  dCTEdischargeNC,

                  dHsuspects,

                  dHtot
                  )))
  })
}
