#' @title Differential model for SEHIRD with contact tracing, testing and isolation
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

    N <- Su + Eu + Iu + Ru + Du +
      Id + Rd + Dd +
      Sc + Ec + Ic + Rc + Dc +
      H + HS + HSN + RH + DH

    #---------------------
    # parameters
    #---------------------
    #transmission
    lambda <- beta_hat*c*(Iu + (1-epsilon)*Ic)/N + betaH*(H+HS+Id)/N

    lambda_bis <- (1-beta_hat)*c*(Iu + (1-epsilon)*Ic)/N

    #going to CTE from Su
    mu <- alert*(Iu + Id + Ic + H + HS)/N

    #contact tracing
    New_cases <- Id
    # New_cases <- gammaTest*Iu + gammaTestC*Ic + gammaTH*HS
    f <- eta
    # f <- eta*New_cases/N

    #---------------------
    # Undetected
    #---------------------

    dSu <- - lambda*Su - mu*Su - f*NCiSu + gammaDischarge*HSN + omega*Sc #discharged from contact list

    dEu <- lambda*Su + #from Su
      lambda*(1-epsilon)*Sc - #from Sc
      sigma*Eu - #to Iu
      f*Eu#contact traced

    dIu <- sigma*Eu - gamma*Iu - gammaTest*Iu - gammaH*Iu - f*Iu

    dRu <- (1-delta)*gamma*Iu

    dDu <- delta*gamma*Iu #we have data about

    #---------------------
    # transfered to CT
    #---------------------
    dId <- gammaTest*Iu + gammaTestC*Ic - gammaTransfer*Id - gammaD*Id

    #doesnt go to the CTE and dies or recovers in the CT
    dRd <- (1-delta)*gammaD*Id #no data

    dDd <- delta*gammaD*Id #no data

    # -----------------------
    # contacts isolated
    # -----------------------

    dSc <- f*NCiSu - omega*Sc - mu*Sc - lambda*(1-epsilon)*Sc

    dEc <- f*Eu - sigma*Ec

    dIc <- sigma*Ec +
      f*Iu - #contact traced
      gammaHC*Ic - #hospitalized
      gammaTestC*Ic - #transit centre
      gamma*Ic #recovers or dies

    dRc <- (1-delta)*gamma*Ic

    dDc <- delta*gamma*Ic

    #---------------------
    # hospital CTE
    #---------------------

    dHSN <- mu*Su + mu*Sc - gammaDischarge*HSN

    dHS <- gammaH*Iu + gammaHC*Ic - gammaTH*HS

    dH <- gammaTransfer*Id + gammaTH*HS - gammaRH*H

    dRH <- (1-deltaH)*gammaRH*H #we have data

    dDH <- deltaH*gammaRH*H #we have data

    # -----------------------
    # auxiliary variables
    # -----------------------

    dNCiSu <- lambda_bis*Su - lambda*NCiSu - gamma*NCiSu - f*NCiSu - mu*NCiSu


    # -----------------------
    # Total variables
    # -----------------------

    dIdtot <- gammaTH*HS + gammaTest*Iu + gammaTestC*Ic #total detected alive

    dDcommunity <- dDu + dDc #deaths in the community

    dComDetect <- gammaTestC*Ic + dDc #new cases detected from the contact list

    dCTEarrivals <-  mu*Su + gammaH*Iu + gammaHC*Ic + gammaTransfer*Id

    dCTEdischargeNC <- gammaDischarge*HSN

    dHsuspects <- dHSN + dHS

    dHtot <- dHSN + dHS + dH

    dContacts <- dSc + dEc + dIc

    return(list(c(dSu,
                  dEu,
                  dIu,
                  dRu,
                  dDu,

                  dId,
                  dRd,
                  dDd,

                  dSc,
                  dEc,
                  dIc,
                  dRc,
                  dDc,

                  dH,
                  dHS,
                  dHSN,
                  dRH,
                  dDH,

                  dNCiSu,

                  dIdtot,
                  dDcommunity,
                  dComDetect,

                  dCTEarrivals,
                  dCTEdischargeNC,

                  dHsuspects,
                  dHtot,

                  dContacts
    )))
  })
}
