#' @title Get names of states in model
#' @description
#' Get names of states in model
#' @param model_type string describing model type
#' @return list like object of $names (names of states to call model functions)  and $all_names: all the names of states returned by model function
#' @export
#'
names_states <- function(model_type){
  if (model_type=="SEIRD"){
    names <- c("S","E","I","R","D")
    all_names <- c("S","E","I","R","D","Itot")
    names_vax <- c("V","EV","IV")

    names_tti <- c("Su","Eu","Iu","Ru","Du",
                   "Id","Rd","Dd")

    all_names_tti <- c("Su","Eu","Iu","Ru","Du",
                        "Id","Rd","Dd",
                        "Idtot","Dtot")


    names_tti_contacts <- c("Su", "Eu", "Iu", "Ru", "Du",
                            "Sc", "Ec", "Ic", "Rc", "Dc",
                            "Id", "NCiSu")

    all_names_tti_contacts <- c("Su", "Eu", "Iu", "Ru", "Du",
                                "Sc", "Ec", "Ic", "Rc", "Dc",
                                "Id",
                                "NCiSu",
                                "Idtot",
                                "Contacts")

    return(list(names=names,
                all_names=all_names,
                names_vax=names_vax,

                names_tti=names_tti,
                all_names_tti=all_names_tti,

                names_tti_contacts=names_tti_contacts,
                all_names_tti_contacts=all_names_tti_contacts
    ))
  } else if (model_type=="SEIFRD"){
    names <- c("S","E","I","Fu","R","D")
    all_names <- c("S","E","I","Fu","R","D","Itot","Dinst")
    names_vax <- c("V", "EV", "IV", "FuV")

    return(list(names=names,
                all_names=all_names,
                names_vax=names_vax))
  } else if (model_type=="SEIHRD"){
    names <- c("S", "E", "I", "H", "R", "RH", "D", "DH")
    all_names <- c(names, "Itot", "Dtot")

    names_vax <- c("V", "EV","IV", "HV")

    #with detection in CT
    names_tti <- c("Su","Eu","Iu","Ru","Du",
                   "Id","Rd","Dd",
                   "H","HS","HSN","RH","DH")

    names_tti_vax <- c("Sv","Ev","Iv","Rv","Dv",
                       "Idv","Rdv","Ddv",
                       "Hv","HSv","HSNv","RHv","DHv",
                       "Sv2","Ev2","Iv2","Rv2","Dv2",
                       "Idv2","Rdv2","Ddv2",
                       "Hv2","HSv2","HSNv2","RHv2","DHv2")


    all_names_tti <- c(names_tti,
                       "Idtot",
                       "CTEarrivals",
                       "CTEdischargeNC",
                       "Hsuspects",
                       "Htot"
                       )

    all_names_tti_vax <- c(names_tti,
                           names_tti_vax,
                           "Idtot",
                           "CTEarrivals",
                           "CTEdischargeNC",
                           "Hsuspects",
                           "Htot"
                           )

    #with detection and contact tracing
    names_tti_contacts <-c("Su","Eu","Iu","Ru","Du",
                           "Id","Rd","Dd",
                           "Sc","Ec","Ic","Rc", "Dc",
                           "H","HS","HSN","RH","DH",
                           "NCiSu")

    all_names_tti_contacts <- c(names_tti_contacts,
                                "Idtot",
                                "Dcommunity",
                                "ComDetect",

                                "CTEarrivals",
                                "CTEdischargeNC",

                                "Hsuspects",
                                "Htot",

                                "Contacts")

    names_tti_contacts_suspects <- names_tti_contacts

    all_names_tti_contacts_suspects <- all_names_tti_contacts


    return(list(names=names,
                all_names=all_names,
                names_vax=names_vax,

                names_tti=names_tti,
                names_tti_vax=names_tti_vax,
                all_names_tti=all_names_tti,
                all_names_tti_vax=all_names_tti_vax,

                names_tti_contacts=names_tti_contacts,
                all_names_tti_contacts=all_names_tti_contacts,

                names_tti_contacts_suspects=names_tti_contacts_suspects,
                all_names_tti_contacts_suspects=all_names_tti_contacts_suspects
                ))

  } else if (model_type=="SEIHFRD"){
    names <- c("S", "E", "I", "H", "Fu", "R", "RH", "D")
    all_names <- c("S", "E", "I", "H", "Fu", "R", "RH", "D", "Itot", "Dinst", "DinstH")
    names_vax <- c("V","EV","IV", "HV", "FuV" )

    return(list(names=names,
                all_names=all_names,
                names_vax=names_vax))
  }


}
