#' @title Differential model for SEHIRD with contact tracing, testing and isolation
#' @description
#' Differential model for SEIHR
#' @param t time of prediction
#' @param state named vector of S, E, I, H, R
#' @param pars vector of parameters
#' @return a list object with dS, dE, dI, dR, dD
#' @export
#'
diff_model_seihrd_tti_vax <- function(t, state, pars){
  with(as.list(c(state, pars)), {

    N <- Su + Eu + Iu + Ru + Du +
      Id + Rd + Dd +
      H + HS + HSN + RH + DH +
      Sv + Ev + Iv + Rv + Dv +
      Idv + Rdv + Ddv +
      Hv + HSv + HSNv + RHv + DHv +
      Sv2 + Ev2 + Iv2 + Rv2 + Dv2 +
      Idv2 + Rdv2 + Ddv2 +
      Hv2 + HSv2 + HSNv2 + RHv2 + DHv2

    #parameters
    lambda <- beta*(Iu)/N + beta*(1-epsilon_i)*Iv/N + beta*(1-epsilon_i2)*Iv2/N +
      betaH*(H+HS+Id)/N + betaH*(1-epsilon_i)*(Hv+HSv+Idv)/N + betaH*(1-epsilon_i2)*(Hv2+HSv2+Idv2)/N

    lambdaV <- (1-epsilon_i)*lambda
    lambdaV2 <- (1-epsilon_i2)*lambda

    deltaV <- (1-epsilon_i)*delta
    deltaHV <- (1-epsilon_i)*deltaH

    deltaV2 <- (1-epsilon_i2)*delta
    deltaHV2 <- (1-epsilon_i2)*deltaH

    mu <- alert*(Iu+H+HS+Id)/N


    #---------------------
    # Undetected
    #---------------------

    dSu <- - lambda*Su - mu*Su - gammaV*Su - gammaV2*Su + gammaDischarge*HSN

    dEu <- lambda*Su - sigma*Eu

    dIu <- sigma*Eu - gamma*Iu - gammaTest*Iu - gammaH*Iu

    dRu <- (1-delta)*gamma*Iu

    dDu <- delta*gamma*Iu #we have data about


    #---------------------
    # transfered to CT
    #---------------------
    dId <- gammaTest*Iu - gammaTransfer*Id - gammaD*Id

    #doesnt go to the CTE and dies or recovers in the CT
    dRd <- (1-deltaH)*gammaD*Id #no data

    dDd <- deltaH*gammaD*Id #no data


    #---------------------
    # hospital
    #---------------------

    dHSN <- mu*Su - gammaDischarge*HSN

    dHS <- gammaH*Iu - gammaTH*HS

    dH <- gammaTransfer*Id + gammaTH*HS - gammaRH*H

    dRH <- (1-deltaH)*gammaRH*H #we have data

    dDH <- deltaH*gammaRH*H #we have data

    #########################################################################
    ## VACCINATED Z VIRUS ###################################################
    #########################################################################

    #---------------------
    # Undetected
    #---------------------

    dSv <- gammaV*Su - lambdaV*Sv - mu*Sv + gammaDischarge*HSNv

    dEv <- lambdaV*Sv - sigma*Ev

    dIv <- sigma*Ev - gamma*Iv - gammaTest*Iv - gammaH*Iv

    dRv <- (1-deltaV)*gamma*Iv

    dDv <- deltaV*gamma*Iv #we have data about

    #---------------------
    # transfered to CT
    #---------------------
    dIdv <- gammaTest*Iv - gammaTransfer*Idv - gammaD*Idv

    #doesnt go to the CTE and dies or recovers in the CT
    dRdv <- (1-deltaHV)*gammaD*Idv #no data

    dDdv <- deltaHV*gammaD*Idv #no data

    #---------------------
    # hospital
    #---------------------

    dHSNv <- mu*Sv - gammaDischarge*HSNv

    dHSv <- gammaH*Iv - gammaTH*HSv

    dHv <- gammaTransfer*Idv + gammaTH*HSv - gammaRH*Hv

    dRHv <- (1-deltaHV)*gammaRH*Hv #we have data

    dDHv <- deltaHV*gammaRH*Hv #we have data



    #########################################################################
    ## VACCINATED B VIRUS ###################################################
    #########################################################################

    #---------------------
    # Undetected
    #---------------------

    dSv2 <- gammaV2*Su - lambdaV2*Sv2 - mu*Sv2 + gammaDischarge*HSNv2

    dEv2 <- lambdaV2*Sv2 - sigma*Ev2

    dIv2 <- sigma*Ev2 - gamma*Iv2 - gammaTest*Iv2 - gammaH*Iv2

    dRv2 <- (1-deltaV2)*gamma*Iv2

    dDv2 <- deltaV2*gamma*Iv2 #we have data about

    #---------------------
    # transfered to CT
    #---------------------
    dIdv2 <- gammaTest*Iv2 - gammaTransfer*Idv2 - gammaD*Idv2

    #doesnt go to the CTE and dies or recovers in the CT
    dRdv2 <- (1-deltaHV2)*gammaD*Idv2 #no data

    dDdv2 <- deltaHV2*gammaD*Idv2 #no data

    #---------------------
    # hospital
    #---------------------

    dHSNv2 <- mu*Sv2 - gammaDischarge*HSNv2

    dHSv2 <- gammaH*Iv2 - gammaTH*HSv2

    dHv2 <- gammaTransfer*Idv2 + gammaTH*HSv2 - gammaRH*Hv2

    dRHv2 <- (1-deltaHV2)*gammaRH*Hv2 #we have data

    dDHv2 <- deltaHV2*gammaRH*Hv2 #we have data

    #---------------------
    # total variables
    #---------------------
    #total detected alive
    dIdtot <- gammaTH*HS + gammaTest*Iu + gammaTH*HSv + gammaTest*Iv

    dCTEarrivals <-  mu*Su + mu*Sv + gammaH*Iu + gammaTransfer*Id + gammaH*Iv + gammaTransfer*Idv

    dCTEdischargeNC <- gammaDischarge*HSN + gammaDischarge*HSNv

    dHsuspects <- dHSN + dHS +  dHSNv + dHSv

    dHtot <- dHSN + dHS + dH + dHSNv + dHSv + dHv

    return(list(c(dSu,
                  dEu,
                  dIu,
                  dRu,
                  dDu,

                  dId,

                  dRd,
                  dDd,

                  dH,
                  dHS,
                  dHSN,

                  dRH,
                  dDH,

                  dSv,
                  dEv,
                  dIv,
                  dRv,
                  dDv,

                  dIdv,

                  dRdv,
                  dDdv,

                  dHv,
                  dHSv,
                  dHSNv,

                  dRHv,
                  dDHv,

                  dSv2,
                  dEv2,
                  dIv2,
                  dRv2,
                  dDv2,

                  dIdv2,

                  dRdv2,
                  dDdv2,

                  dHv2,
                  dHSv2,
                  dHSNv2,

                  dRHv2,
                  dDHv2,

                  dIdtot,

                  dCTEarrivals,

                  dCTEdischargeNC,

                  dHsuspects,

                  dHtot
    )))
  })
}
