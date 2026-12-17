## Deel 3: Aanvullende analyses
#
# Dit deel bevat vooraf bepaalde aanvullende en exploratieve analyses.
#
# Onderdelen:
# 1. Libraries, data en cohort-analyseflow
# 2. Algemene instellingen en functies
# 3. Interactie predictor x tijd x MS-type + forestplot
# 4. Interactie predictor x tijd x DMT + forestplot
# 5. Random-effects structuur
# 6. Missingness-analyse
# 7. Veranderingscorrelaties, progressie-aantallen, baselinegroepstoetsen en figuren
# 8. Jaarlijkse predictorveranderingen en correlaties met uitkomsten
# 9. Gevoeligheidsanalyse covariaten
# 10. MS-type- en DMT-groepshellingen, paarvergelijkingen en trajectplots
# 11. Specifieke LMM zonder FU2
# 12. Specifieke LMM met ruwe predictoren
# 13. Baselinepredictoren per EDSS-progressiegroep
# 14. Versterkte inclusie (uitkomst op alle 3 tijdstippen)
# 15. Verzwakte inclusie (uitkomst op baseline)
# 16. Spaghetti-plots per uitkomstmaat
# 17. Baseline-predictorcombinaties op AIC, cross-validatie en specifieke LMM-sensitiviteit
# 18. AIC-selectie met baseline- en delta-predictoren
# 19. Specifieke delta-LMM's en combi-LMM met alle jaarlijkse Δ-predictoren
# 20. Strenge complete-case sensitiviteitsanalyse
# 21. Log-uitkomstsensitiviteit voor specifieke modellen 9-HPT en T25FWT
# 22. Combinatiemodel: QQ-vergelijking van drie normale en drie log-uitkomsten
# 23. Uitvoer

#---------------------------------------------------------------------
# 1. Libraries en data ####

library(dplyr)
library(tidyr)
library(lme4)
library(lmerTest)
library(broom.mixed)
library(performance)
library(ggplot2)
library(purrr)
library(writexl)

# Eén vaste seed maakt Monte-Carlotoetsen en eventuele toevalsprocedures
# reproduceerbaar (staat vóór alle analyses die toeval kunnen gebruiken).
set.seed(20261010)

# Plaats alle invoer en uitvoer naast dit script, ongeacht de huidige
# werkmap waarin RStudio of R is gestart.
bepaal_scriptmap <- function() {
  scriptpad <- NULL
  if (interactive() && requireNamespace("rstudioapi", quietly=TRUE)) {
    scriptpad <- tryCatch(rstudioapi::getActiveDocumentContext()$path,
                          error=function(e) NULL)
  }
  if (is.null(scriptpad) || !length(scriptpad) || is.na(scriptpad[1]) || !nzchar(scriptpad[1])) {
    bestand_arg <- grep("^--file=", commandArgs(trailingOnly=FALSE), value=TRUE)
    if (length(bestand_arg)) scriptpad <- sub("^--file=", "", bestand_arg[1])
  }
  if (!is.null(scriptpad) && length(scriptpad) && !is.na(scriptpad[1]) && nzchar(scriptpad[1]) && file.exists(scriptpad[1])) {
    return(dirname(normalizePath(scriptpad[1], winslash="/", mustWork=TRUE)))
  }
  normalizePath(getwd(), winslash="/", mustWork=TRUE)
}
scriptmap <- bepaal_scriptmap()
if (file.exists(file.path(scriptmap, "ms_data_voor_analyse.rds"))) {
  projectmap <- scriptmap
} else if (file.exists(file.path(dirname(scriptmap), "ms_data_voor_analyse.rds"))) {
  projectmap <- dirname(scriptmap)
} else {
  projectmap <- scriptmap
}
setwd(projectmap)
uitvoermappen <- c("figuren/QQ plots/deel 3", "figuren/Forestplots/deel 3",
                   "figuren/Heatmaps/deel 3", "figuren/Overige figuren/deel 3",
                   "excel/deel 3", "csv/deel 3", "logs/deel 3")
for (d in uitvoermappen) dir.create(d, recursive=TRUE, showWarnings=FALSE)
cat("Uitvoerbasis Deel 3:", projectmap, "\n")
cat("Excel:", file.path(projectmap, "excel", "deel 3"),
    "| CSV:", file.path(projectmap, "csv", "deel 3"),
    "| Figuren:", file.path(projectmap, "figuren"), "\n")
write_xlsx <- function(x, path, ...) {
  stem <- tools::file_path_sans_ext(basename(path))
  if (is.data.frame(x) && ncol(x)==0) x <- tibble::tibble(Status="Geen resultaten beschikbaar")
  writexl::write_xlsx(x, file.path("excel", "deel 3", paste0(stem, ".xlsx")), ...)
  if (is.list(x) && !is.data.frame(x)) {
    noms <- names(x); if (is.null(noms)) noms <- paste0("feuille", seq_along(x))
    for (i in seq_along(x)) {
      tabnaam <- gsub("[^[:alnum:]_-]+", "_", noms[i])
      tab <- x[[i]]; if (is.data.frame(tab) && ncol(tab)==0) tab <- tibble::tibble(Status="Geen resultaten beschikbaar")
      utils::write.csv2(tab, file.path("csv", "deel 3", paste0(stem, "__", tabnaam, ".csv")), row.names=FALSE, na="")
    }
  } else utils::write.csv2(x, file.path("csv", "deel 3", paste0(stem, ".csv")), row.names=FALSE, na="")
}
ggsave <- function(filename, plot=ggplot2::last_plot(), ..., path=NULL,
                   device=NULL, scale=1, width=NULL, height=NULL, units="in",
                   dpi=300, limitsize=TRUE, bg=NULL) {
  nm <- basename(filename)
  map <- if (grepl("qq", nm, ignore.case=TRUE)) "QQ plots" else if (grepl("forest", nm, ignore.case=TRUE)) "Forestplots" else if (grepl("heatmap|baselinekenmerken_", nm, ignore.case=TRUE)) "Heatmaps" else "Overige figuren"
  doel <- file.path("figuren", map, "deel 3"); dir.create(doel, recursive=TRUE, showWarnings=FALSE)
  ggplot2::ggsave(filename=nm, plot=plot, ..., path=doel, device=device,
                  scale=scale, width=width, height=height, units=units,
                  dpi=dpi, limitsize=limitsize, bg=bg)
}

ms_data_compleet <- readRDS("ms_data_voor_analyse.rds")
if (!all(c("mstype_bl", "therapyline_bl", "gender_bl") %in% names(ms_data_compleet))) {
  stop("Baselinecovariaten ontbreken. Draai eerst de bijgewerkte Deel 1.")
}
if (!"hoofdsubset_deel2" %in% names(ms_data_compleet)) {
  stop("De hoofdsubsetvlag ontbreekt. Draai eerst de bijgewerkte Deel 1.")
}

# Brain-PAD voor de vooraf bepaalde subgroep is in Deel 1 op NA gezet.
# Alle overige gegevens blijven behouden; predictorspecifieke filters bepalen modelinclusie.

predictoren <- c(
  "NFL_std", "GFAP_std", "nMUCCA_std", "nLesionVol_std",
  "nTBV_std", "nDGMV_std", "Cortex_thickness_std", "Brain_PAD_std"
)

label_predictor <- c(
  NFL_std = "sNfL",
  GFAP_std = "sGFAP",
  nMUCCA_std = "nMUCCA",
  nLesionVol_std = "nLV",
  nTBV_std = "nTBV",
  nDGMV_std = "nDGMV",
  Cortex_thickness_std = "Corticale dikte",
  Brain_PAD_std = "Brain-PAD"
)

uitkomsten <- c("edss", "HPT9", "T25FWT")

uitkomst_labels_plotvolgorde <- c("EDSS","9HPT","T25FWT","Progressie in minstens één maat (BL–FU2)","Progressie in alle drie maten (BL–FU2)")


label_uitkomst <- c(
  edss = "EDSS",
  HPT9 = "9HPT",
  T25FWT = "T25FWT",
  composiet_any = "Progressie in minstens één maat (BL–FU2)",
  composiet_alle_drie = "Progressie in alle drie maten (BL–FU2)"
)

label_uitkomst <- stats::setNames(factor(unname(label_uitkomst), levels=uitkomst_labels_plotvolgorde), names(label_uitkomst))
progressie_groep_levels <- c(
  "Geen progressie", "EDSS progressie", "9HPT progressie", "T25FWT progressie",
  "9HPT en EDSS", "9HPT en T25FWT", "EDSS en T25FWT",
  "Progressie in alle drie de maten"
)

# Progressie wordt bepaald tussen baseline (TP1) en FU2 (TP3).
# EDSS-drempels zijn baseline-afhankelijk. Baseline EDSS 0.5 valt onder
# de gebruikelijke +1.0-puntregel voor baselinewaarden >0 en <=5.0.
# Voor 9-HPT en T25FWT geldt een stijging van minstens 20% t.o.v. baseline.
maak_progressie_bl_fu2 <- function(data) {
  uit <- data %>%
    filter(TimePoint %in% c(1, 3)) %>%
    select(patient_id, TimePoint, all_of(uitkomsten)) %>%
    pivot_wider(names_from = TimePoint, values_from = all_of(uitkomsten),
                names_glue = "{.value}_TP{TimePoint}") %>%
    mutate(
      edss_drempel = case_when(
        edss_TP1 == 0 ~ 1.5,
        edss_TP1 > 0 & edss_TP1 <= 5.0 ~ 1.0,
        edss_TP1 >= 5.5 ~ 0.5,
        TRUE ~ NA_real_
      ),
      progressie_edss = case_when(
        !is.na(edss_TP1) & !is.na(edss_TP3) & !is.na(edss_drempel) ~
          edss_TP3 - edss_TP1 >= edss_drempel,
        TRUE ~ NA
      ),
      progressie_9hpt = case_when(
        !is.na(HPT9_TP1) & HPT9_TP1 > 0 & !is.na(HPT9_TP3) ~ HPT9_TP3 >= 1.20 * HPT9_TP1,
        TRUE ~ NA
      ),
      progressie_t25fwt = case_when(
        !is.na(T25FWT_TP1) & T25FWT_TP1 > 0 & !is.na(T25FWT_TP3) ~ T25FWT_TP3 >= 1.20 * T25FWT_TP1,
        TRUE ~ NA
      ),
      alle_componenten_bekend = !is.na(progressie_edss) & !is.na(progressie_9hpt) & !is.na(progressie_t25fwt),
      n_progressiedomeinen = if_else(alle_componenten_bekend,
                                     as.integer(progressie_edss) + as.integer(progressie_9hpt) + as.integer(progressie_t25fwt), NA_integer_),
      progressie_composiet_any = if_else(alle_componenten_bekend,
                                         progressie_edss | progressie_9hpt | progressie_t25fwt, NA),
      progressie_alle_drie = if_else(alle_componenten_bekend,
                                     progressie_edss & progressie_9hpt & progressie_t25fwt, NA),
      progressie_groep = case_when(
        !alle_componenten_bekend ~ NA_character_,
        n_progressiedomeinen == 0 ~ "Geen progressie",
        n_progressiedomeinen == 1 & progressie_edss ~ "EDSS progressie",
        n_progressiedomeinen == 1 & progressie_9hpt ~ "9HPT progressie",
        n_progressiedomeinen == 1 & progressie_t25fwt ~ "T25FWT progressie",
        progressie_9hpt & progressie_edss & !progressie_t25fwt ~ "9HPT en EDSS",
        progressie_9hpt & progressie_t25fwt & !progressie_edss ~ "9HPT en T25FWT",
        progressie_edss & progressie_t25fwt & !progressie_9hpt ~ "EDSS en T25FWT",
        n_progressiedomeinen == 3 ~ "Progressie in alle drie de maten"
      )
    )
  uit
}

progressie_bl_fu2 <- maak_progressie_bl_fu2(ms_data_compleet)

# Beschrijvende analyseflow: deelnemers en beschikbare uitkomsten per bezoek.
flow_deelnemers <- tibble(
  stap=c("MS-patiënten in analyseklaar bestand", "Met baseline-uitkomst EDSS",
         "Met baseline-uitkomst 9HPT", "Met baseline-uitkomst T25FWT",
         "Met alle baselinepredictoren"),
  n_patienten=c(
    dplyr::n_distinct(ms_data_compleet$patient_id),
    ms_data_compleet %>% filter(TimePoint==1,!is.na(edss)) %>% summarise(n=n_distinct(patient_id)) %>% pull(n),
    ms_data_compleet %>% filter(TimePoint==1,!is.na(HPT9)) %>% summarise(n=n_distinct(patient_id)) %>% pull(n),
    ms_data_compleet %>% filter(TimePoint==1,!is.na(T25FWT)) %>% summarise(n=n_distinct(patient_id)) %>% pull(n),
    ms_data_compleet %>% filter(TimePoint==1,if_all(all_of(predictoren),~!is.na(.))) %>% summarise(n=n_distinct(patient_id)) %>% pull(n)
  )
)
flow_bezoeken <- ms_data_compleet %>% group_by(TimePoint) %>%
  summarise(n_patienten=n_distinct(patient_id),
            EDSS_beschikbaar=sum(!is.na(edss)), HPT9_beschikbaar=sum(!is.na(HPT9)),
            T25FWT_beschikbaar=sum(!is.na(T25FWT)), .groups="drop")
write_xlsx(list("Deelnemers"=flow_deelnemers,"Per meetmoment"=flow_bezoeken),
           "cohort_analyseflow_deel3.xlsx")

#---------------------------------------------------------------------
# 2. Algemene instellingen en functies ####

# In de aanvullende analyses wordt dezelfde covariaatstructuur gebruikt als
# in Deel 2. MS-type, behandellijn en geslacht zijn de baselinewaarden; dit
# voorkomt correctie voor waarden die na baseline kunnen zijn veranderd.

covariaten <- "leeftijd_onset_bl_c + leeftijd_bl_c + mstype_bl + therapyline_bl + gender_bl"

# nobars() is verhuisd van lme4 naar het pakket reformulas; deze wrapper
# gebruikt reformulas als dat beschikbaar is en anders lme4.
nobars_veilig <- function(f) {
  if (requireNamespace("reformulas", quietly=TRUE)) reformulas::nobars(f) else lme4::nobars(f)
}

# Aantallen uit een gefit model. Als lme4::ngrps() of nobs() het object niet
# herkent, valt de functie terug op de slots van het model en meldt ze de klasse,
# zodat zichtbaar wordt welk object er in plaats van een mixed model binnenkomt.
n_model_patienten <- function(model) {
  if (is.null(model)) return(NA_integer_)
  groepen <- tryCatch(lme4::ngrps(model), error=function(e) NULL)
  if (is.null(groepen) && isS4(model) && methods::.hasSlot(model, "flist")) {
    groepen <- vapply(model@flist, nlevels, 1L)
  }
  if (is.null(groepen)) {
    message("n_model_patienten: onverwachte modelklasse: ", paste(class(model), collapse="/"))
    return(NA_integer_)
  }
  if (!length(groepen)) NA_integer_ else as.integer(groepen[1])
}
n_model_observaties <- function(model) {
  if (is.null(model)) return(NA_integer_)
  n <- tryCatch(as.integer(stats::nobs(model)), error=function(e) NULL)
  if (is.null(n) && isS4(model) && methods::.hasSlot(model, "frame")) n <- nrow(model@frame)
  if (is.null(n)) NA_integer_ else n
}
beschrijf_lmm_selectie_deel3 <- function(formule_tekst) {
  dplyr::case_when(
    grepl("tijd_na_FU1|FU1.*FU2",formule_tekst,ignore.case=TRUE) ~
      "Jaarlijkse predictorverandering van BL naar FU1; uitkomstmetingen op FU1 en FU2; complete cases voor modeltermen en baselinecovariaten.",
    grepl("log_|log1p_",formule_tekst) ~
      "Log-sensitiviteitsgroep met BL en FU1 uitkomst beschikbaar; positieve uitkomstwaarden vereist waar log() wordt gebruikt; complete cases voor het model.",
    grepl("predictor_sq",formule_tekst) ~
      "Baselinepredictor en baseline-uitkomst beschikbaar plus ten minste één follow-upuitkomst; complete cases voor modeltermen en baselinecovariaten.",
    TRUE ~
      "Per sectie geselecteerde PwMS met baselinepredictor en baseline-uitkomst plus FU1-uitkomst; complete cases voor alle modeltermen en baselinecovariaten."
  )
}

# Centrale registratie van aantallen uit ieder LMM dat via draai_lmm() loopt.
analyse_N_deel3_lmm <- list()

status_lmm <- function(model) {
  if (is.null(model)) return(list(convergent=FALSE,singulier=NA,
                                  convergentie_melding="Model kon niet worden geschat."))
  checks <- tryCatch(unlist(check_convergence(model)),error=function(e) FALSE)
  convergent <- length(checks)>0L && all(checks %in% TRUE)
  berichten <- model@optinfo$conv$lme4$messages
  if (is.null(berichten)) berichten <- character()
  opt_code <- model@optinfo$conv$opt
  if (length(opt_code) && any(opt_code != 0,na.rm=TRUE))
    berichten <- c(berichten,paste0("Optimizercode: ",paste(opt_code,collapse=",")))
  if (!convergent && !length(berichten))
    berichten <- "check_convergence signaleert een probleem zonder extra melding."
  list(convergent=convergent,singulier=lme4::isSingular(model),
       convergentie_melding=if(convergent && !length(berichten)) "" else
         paste(berichten,collapse="; "))
}

# Residuencontrole voor ieder aanvullend LMM dat via de centrale wrapper loopt.
qq_teller <- 0L
maak_residu_qq <- function(model, titel = "LMM") {
  if (is.null(model)) return(invisible(NULL))
  qq_teller <<- qq_teller + 1L
  formule_model <- paste(deparse(formula(model)), collapse = " ")
  veilige_naam <- gsub("[^A-Za-z0-9_-]+", "_", formule_model)
  veilige_naam <- substr(veilige_naam, 1, 90)
  d <- data.frame(residu = resid(model), voorspeld=fitted(model))
  p <- ggplot(d, aes(sample = residu)) + stat_qq() + stat_qq_line(color = "#B2182B") +
    labs(title = paste("QQ-plot van de residuen:", titel),
         x = "Theoretische kwantielen", y = "Residuen") + theme_minimal()
  ggsave(sprintf("qq_deel3_model_%03d_%s.png", qq_teller, veilige_naam),
         p, width = 5.5, height = 4.5, dpi = 250)
  p_fit <- ggplot(d,aes(x=voorspeld,y=residu)) + geom_point(alpha=.45,size=1) +
    geom_hline(yintercept=0,linetype="dashed",color="#B2182B") +
    geom_smooth(method="loess",se=FALSE,color="#2166AC",linewidth=.8) +
    labs(title=paste("Residuen versus voorspelde waarden:",titel),
         x="Voorspelde waarden",y="Residuen") + theme_minimal()
  ggsave(sprintf("residu_fitted_deel3_model_%03d_%s.png",qq_teller,veilige_naam),
         p_fit,width=6,height=4.5,dpi=250)
}

# Functie om een LMM te draaien met dezelfde random-effects strategie als Deel 2.
draai_lmm <- function(data, formule_vol, formule_simpel) {
  
  model <- tryCatch(
    lmer(formule_vol, data = data, REML = TRUE),
    error = function(e) NULL
  )
  
  model_type <- "volledig (random intercept + slope)"
  
  if (is.null(model) ||
      isSingular(model) ||
      !all(unlist(check_convergence(model)))) {
    
    model <- tryCatch(
      lmer(formule_simpel, data = data, REML = TRUE),
      error = function(e) NULL
    )
    
    model_type <- "versimpeld (alleen random intercept)"
    
    if (is.null(model)) {
      model_type <- "mislukt"
    }
  }
  
  if (!is.null(model)) {
    status_model <- status_lmm(model)
    f <- formula(model)
    uitkomst_naam <- as.character(f[[2]])
    uitkomst_label <- unname(label_uitkomst[uitkomst_naam])
    if (is.na(uitkomst_label)) uitkomst_label <- uitkomst_naam
    model_terms <- attr(terms(nobars_veilig(f)), "term.labels")
    tijd_terms <- grep("^tijd_jaren_bl:", model_terms, value=TRUE)
    groepsinteractie <- any(grepl("mstype_bl|therapyline_bl", tijd_terms))
    predictors_in_model <- sub("^tijd_jaren_bl:", "", tijd_terms)
    predictors_in_model <- predictors_in_model[!grepl("mstype_bl|therapyline_bl", predictors_in_model)]
    predictors_in_model <- unique(predictors_in_model)
    predictor_labels <- unname(label_predictor[predictors_in_model])
    predictor_labels[is.na(predictor_labels)] <- predictors_in_model[is.na(predictor_labels)]
    model_label <- if (groepsinteractie) "groepsinteractie-LMM" else if (length(predictors_in_model)>1) "combinatie-LMM" else "specifieke LMM"
    analyse_N_deel3_lmm[[length(analyse_N_deel3_lmm)+1L]] <<- tibble(
      analyse=model_label, uitkomst=uitkomst_naam,
      model=paste(deparse(formula(model)),collapse=" "),
      n_patienten=n_model_patienten(model),n_observaties=n_model_observaties(model),
      model_type=model_type,
      random_effects_structuur=if(grepl("volledig",model_type))
        "Random intercept + tijdshelling" else "Alleen random intercept",
      convergent=status_model$convergent,singulier=status_model$singulier,
      convergentie_melding=status_model$convergentie_melding,
      n_patienten_voor_model=dplyr::n_distinct(data$patient_id),
      n_observaties_voor_model=nrow(data),
      selectie=beschrijf_lmm_selectie_deel3(paste(deparse(formula(model)),collapse=" ")))
    maak_residu_qq(model, paste(uitkomst_label, model_label,
                                if (length(predictor_labels)) paste(predictor_labels,collapse=", ") else ""))
  }
  status_model <- status_lmm(model)
  list(model = model, model_type = model_type,
       convergent=status_model$convergent,singulier=status_model$singulier,
       convergentie_melding=status_model$convergentie_melding,
       random_effects_structuur=if(is.null(model)) NA_character_ else
         if(grepl("volledig",model_type)) "Random intercept + tijdshelling" else "Alleen random intercept")
}

# Baseline predictor + baseline outcome + FU1 outcome.
filter_hoofd <- function(data, predictor, outcome) {
  
  bl <- data %>%
    filter(TimePoint == 1,
           !is.na(.data[[predictor]]),
           !is.na(.data[[outcome]])) %>%
    pull(patient_id)
  
  fu1 <- data %>%
    filter(TimePoint == 2,
           !is.na(.data[[outcome]])) %>%
    pull(patient_id)
  
  geschikte <- intersect(bl, fu1)
  
  data %>%
    filter(patient_id %in% geschikte,
           !is.na(.data[[outcome]]))
}



#---------------------------------------------------------------------
# 3. Interactie predictor x tijd x MS-type ####
#
# Hier wordt niet gesplitst in kleine datasets. De interactie wordt in één
# model getest. Dit is statistisch efficiënter en test rechtstreeks of het
# longitudinale verband tussen predictor en uitkomst verschilt per MS-type.

subtype_resultaten <- list()

for (outcome in uitkomsten) {
  for (predictor in predictoren) {
    
    data_model <- filter_hoofd(ms_data_compleet, predictor, outcome) %>%
      filter(!is.na(mstype_bl))
    
    formule_vol <- as.formula(paste0(
      outcome, " ~ tijd_jaren_bl * ", predictor, " * mstype_bl + ",
      covariaten,
      " + (1 + tijd_jaren_bl | patient_id)"
    ))
    
    formule_simpel <- as.formula(paste0(
      outcome, " ~ tijd_jaren_bl * ", predictor, " * mstype_bl + ",
      covariaten,
      " + (1 | patient_id)"
    ))
    
    uitslag <- draai_lmm(data_model, formule_vol, formule_simpel)
    
    if (is.null(uitslag$model)) next
    
    coefs <- tidy(
      uitslag$model,
      effects = "fixed",
      conf.int = TRUE
    ) %>%
      filter(vapply(strsplit(term, ":", fixed=TRUE), function(parts)
        "tijd_jaren_bl" %in% parts && predictor %in% parts &&
          any(startsWith(parts, "mstype_bl")), logical(1)))
    
    if (nrow(coefs) > 0) {
      coefs$uitkomst <- outcome
      coefs$predictor <- predictor
      coefs$n_patienten <- n_model_patienten(uitslag$model)
      coefs$n_observaties <- n_model_observaties(uitslag$model)
      coefs$model_type <- uitslag$model_type
      subtype_resultaten[[paste(outcome, predictor)]] <- coefs
    }
  }
}

subtype_tabel <- bind_rows(subtype_resultaten)

if (nrow(subtype_tabel) > 0) {
  subtype_tabel <- subtype_tabel %>%
    mutate(p_adjusted = p.adjust(p.value, method = "BH"))
  
  print(subtype_tabel)
  write_xlsx(
    subtype_tabel,
    "aanvullend_interactie_MS_subtype.xlsx"
  )
  subtype_plotdata <- subtype_tabel %>%
    mutate(predictor_label=unname(label_predictor[predictor]),
           contrast=sub(".*:mstype_bl", "MS-type ", term),
           uitkomst_label=unname(label_uitkomst[uitkomst]),
           rijlabel=paste(predictor_label, contrast, sep=" — "))
  subtype_rijniveaus <- subtype_plotdata %>% distinct(predictor,rijlabel) %>%
    arrange(match(predictor,predictoren),rijlabel) %>% pull(rijlabel)
  subtype_plotdata$rijlabel <- factor(subtype_plotdata$rijlabel,levels=rev(subtype_rijniveaus))
  p_subtype <- ggplot(subtype_plotdata, aes(x=estimate, y=rijlabel)) +
    geom_vline(xintercept=0, linetype="dashed", color="grey40") +
    geom_point() + geom_errorbar(aes(xmin=conf.low, xmax=conf.high), width=.2) +
    facet_wrap(~uitkomst_label, scales="free_x", ncol=3) +
    scale_x_continuous(breaks=scales::breaks_pretty(n=5)) +
    labs(title="Verschil in jaarlijkse predictoruitkomstverandering tussen MS-types", x="Verschil in effect op jaarlijkse verandering (95% BI)", y=NULL) +
    theme_minimal(base_size=10)
  ggsave("forestplot_interactie_mstype_predictor.png", p_subtype, width=15, height=10, dpi=300)
}

#---------------------------------------------------------------------
# 4. Interactie predictor x tijd x DMT ####
#
# De DMT/therapyline_bl-interactie wordt eveneens in één model getest.
# Hierdoor wordt niet voor iedere behandelgroep een afzonderlijke kleine
# LMM geschat.

dmt_resultaten <- list()

for (outcome in uitkomsten) {
  for (predictor in predictoren) {
    
    data_model <- filter_hoofd(ms_data_compleet, predictor, outcome) %>%
      filter(!is.na(therapyline_bl))
    
    formule_vol <- as.formula(paste0(
      outcome, " ~ tijd_jaren_bl * ", predictor, " * therapyline_bl + ",
      covariaten,
      " + (1 + tijd_jaren_bl | patient_id)"
    ))
    
    formule_simpel <- as.formula(paste0(
      outcome, " ~ tijd_jaren_bl * ", predictor, " * therapyline_bl + ",
      covariaten,
      " + (1 | patient_id)"
    ))
    
    uitslag <- draai_lmm(data_model, formule_vol, formule_simpel)
    
    if (is.null(uitslag$model)) next
    
    coefs <- tidy(
      uitslag$model,
      effects = "fixed",
      conf.int = TRUE
    ) %>%
      filter(vapply(strsplit(term, ":", fixed=TRUE), function(parts)
        "tijd_jaren_bl" %in% parts && predictor %in% parts &&
          any(startsWith(parts, "therapyline_bl")), logical(1)))
    
    if (nrow(coefs) > 0) {
      coefs$uitkomst <- outcome
      coefs$predictor <- predictor
      coefs$n_patienten <- n_model_patienten(uitslag$model)
      coefs$n_observaties <- n_model_observaties(uitslag$model)
      coefs$model_type <- uitslag$model_type
      dmt_resultaten[[paste(outcome, predictor)]] <- coefs
    }
  }
}

dmt_tabel <- bind_rows(dmt_resultaten)

if (nrow(dmt_tabel) > 0) {
  dmt_tabel <- dmt_tabel %>%
    mutate(p_adjusted = p.adjust(p.value, method = "BH"))
  
  print(dmt_tabel)
  write_xlsx(
    dmt_tabel,
    "aanvullend_interactie_DMT.xlsx"
  )
  dmt_plotdata <- dmt_tabel %>%
    mutate(predictor_label=unname(label_predictor[predictor]),
           contrast=sub(".*:therapyline_bl", "DMT ", term),
           uitkomst_label=unname(label_uitkomst[uitkomst]),
           rijlabel=paste(predictor_label, contrast, sep=" — "))
  dmt_rijniveaus <- dmt_plotdata %>% distinct(predictor,rijlabel) %>%
    arrange(match(predictor,predictoren),rijlabel) %>% pull(rijlabel)
  dmt_plotdata$rijlabel <- factor(dmt_plotdata$rijlabel,levels=rev(dmt_rijniveaus))
  p_dmt <- ggplot(dmt_plotdata, aes(x=estimate, y=rijlabel)) +
    geom_vline(xintercept=0, linetype="dashed", color="grey40") +
    geom_point() + geom_errorbar(aes(xmin=conf.low, xmax=conf.high), width=.2) +
    facet_wrap(~uitkomst_label, scales="free_x", ncol=3) +
    scale_x_continuous(breaks=scales::breaks_pretty(n=5)) +
    labs(title="Verschil in jaarlijkse predictoruitkomstverandering tussen behandellijnen", x="Verschil in effect op jaarlijkse verandering (95% BI)", y=NULL) +
    theme_minimal(base_size=10)
  ggsave("forestplot_interactie_dmt_predictor.png", p_dmt, width=15, height=10, dpi=300)
}

#---------------------------------------------------------------------
# 5. Random-effects structuur ####
#
# Systematisch bijhouden hoe vaak de random slope succesvol kan worden
# gebruikt en hoeveel modellen terugvallen op alleen een random intercept.
#
# De resultaten worden niet opnieuw als "significant" beoordeeld; het doel
# is te controleren of de modelstructuur stabiel is.

random_effects_resultaten <- list()

for (outcome in uitkomsten) {
  for (predictor in predictoren) {
    
    data_model <- filter_hoofd(ms_data_compleet, predictor, outcome)
    
    formule_vol <- as.formula(paste0(
      outcome, " ~ tijd_jaren_bl * ", predictor, " + ",
      covariaten,
      " + (1 + tijd_jaren_bl | patient_id)"
    ))
    
    formule_simpel <- as.formula(paste0(
      outcome, " ~ tijd_jaren_bl * ", predictor, " + ",
      covariaten,
      " + (1 | patient_id)"
    ))
    
    uitslag <- draai_lmm(data_model, formule_vol, formule_simpel)
    
    random_effects_resultaten[[paste(outcome, predictor)]] <- tibble(
      uitkomst = outcome,
      predictor = predictor,
      n_patienten = n_model_patienten(uitslag$model),
      n_observaties = n_model_observaties(uitslag$model),
      model_type = uitslag$model_type,
      convergent=uitslag$convergent,singulier=uitslag$singulier,
      random_effects_structuur=uitslag$random_effects_structuur,
      convergentie_melding=uitslag$convergentie_melding,
      model_gelukt = !is.null(uitslag$model)
    )
  }
}

random_effects_tabel <- bind_rows(random_effects_resultaten)

print(random_effects_tabel)
write_xlsx(
  random_effects_tabel,
  "aanvullend_random_effects_structuur.xlsx"
)

#---------------------------------------------------------------------
# 6. Missingness-analyse ####
#
# Vergelijk patiënten met alleen baseline met patiënten die ten minste één
# follow-up hebben. Dit beschrijft mogelijke selectiviteit van uitval.
#
# Dit is geen formele MNAR-test: MNAR kan op basis van geobserveerde data
# niet rechtstreeks worden aangetoond. De analyse laat wel zien of er
# aanwijzingen zijn voor systematische verschillen.

baseline <- ms_data_compleet %>%
  filter(TimePoint == 1) %>%
  distinct(patient_id, .keep_all = TRUE)

followup_status <- ms_data_compleet %>%
  group_by(patient_id) %>%
  summarise(
    followup_aanwezig = any(TimePoint %in% c(2, 3) &
                              (!is.na(edss) | !is.na(HPT9) | !is.na(T25FWT))),
    .groups = "drop"
  )

missingness_data <- baseline %>%
  left_join(followup_status, by = "patient_id") %>%
  mutate(
    followup_aanwezig = factor(
      followup_aanwezig,
      levels = c(FALSE, TRUE),
      labels = c("Alleen baseline", "Follow-up aanwezig")
    )
  )

# Beschrijvende categorische variabelen
missingness_cat_vars <- c("mstype_bl", "therapyline_bl", "gender_bl")

missingness_cat <- map_dfr(missingness_cat_vars, function(v) {
  missingness_data %>%
    count(followup_aanwezig, .data[[v]], name = "n") %>%
    group_by(followup_aanwezig) %>%
    mutate(percentage = 100 * n / sum(n)) %>%
    ungroup() %>%
    mutate(variabele = v)
})

print(missingness_cat)
write_xlsx(
  missingness_cat,
  "aanvullend_missingness_categorisch.xlsx"
)

# Beschrijvende continue variabelen
missingness_continue_vars <- c(
  "age", "diagdur", "edss", "HPT9", "T25FWT",
  "NFL_std", "GFAP_std", "nMUCCA_std", "nLesionVol_std",
  "nTBV_std", "nDGMV_std", "Cortex_thickness_std", "Brain_PAD_std"
)

missingness_cont <- map_dfr(missingness_continue_vars, function(v) {
  
  missingness_data %>%
    group_by(followup_aanwezig) %>%
    summarise(
      n = sum(!is.na(.data[[v]])),
      mean = mean(.data[[v]], na.rm = TRUE),
      sd = sd(.data[[v]], na.rm = TRUE),
      median = median(.data[[v]], na.rm = TRUE),
      Q1 = quantile(.data[[v]], 0.25, na.rm = TRUE),
      Q3 = quantile(.data[[v]], 0.75, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(variabele = v)
})

print(missingness_cont)
write_xlsx(
  missingness_cont,
  "aanvullend_missingness_continuous.xlsx"
)

# Visualiseer uitvalstatus en baselineverschillen tussen patiënten met en zonder
# enige beschikbare follow-upuitkomst.
missingness_n <- missingness_data %>% count(followup_aanwezig,name="n_patienten") %>%
  mutate(n_observaties=n_patienten,
         selectie="Eén baseline-rij per patiënt; follow-up = ten minste één beschikbare EDSS-, 9HPT- of T25FWT-meting op FU1 of FU2.")
write_xlsx(missingness_n,"N_missingness_per_followupgroep.xlsx")
p_missing_n <- ggplot(missingness_n,aes(x=followup_aanwezig,y=n_patienten,fill=followup_aanwezig)) +
  geom_col(show.legend=FALSE,width=.65) + geom_text(aes(label=paste0("n = ",n_patienten)),vjust=-.35) +
  labs(title="Patiënten met beschikbare follow-up",x=NULL,y="Aantal patiënten") +
  theme_minimal(base_size=11)
ggsave("missingness_aantallen_followup.png",p_missing_n,width=7,height=5,dpi=300)

missingness_plotdata <- missingness_data %>%
  select(patient_id,followup_aanwezig,all_of(missingness_continue_vars)) %>%
  pivot_longer(all_of(missingness_continue_vars),names_to="variabele",values_to="waarde") %>%
  filter(is.finite(waarde)) %>%
  mutate(variabele=factor(variabele,levels=missingness_continue_vars))
p_missing_cont <- ggplot(missingness_plotdata,aes(x=followup_aanwezig,y=waarde,fill=followup_aanwezig)) +
  geom_boxplot(outlier.shape=NA,alpha=.65,show.legend=FALSE) +
  geom_jitter(width=.12,alpha=.22,size=.55,show.legend=FALSE) +
  facet_wrap(~variabele,scales="free_y",ncol=3) +
  labs(title="Baselinekenmerken naar beschikbaarheid van follow-up",x=NULL,y="Waarde bij baseline") +
  theme_minimal(base_size=9) + theme(axis.text.x=element_text(angle=30,hjust=1))
ggsave("missingness_baselinekenmerken_per_followup.png",p_missing_cont,width=13,height=11,dpi=300)

missingness_cat_plotdata <- purrr::map_dfr(missingness_cat_vars,function(v) {
  missingness_data %>% filter(!is.na(.data[[v]])) %>%
    count(followup_aanwezig,level=.data[[v]],name="n") %>%
    group_by(followup_aanwezig) %>% mutate(percentage=100*n/sum(n)) %>%
    ungroup() %>% mutate(variabele=v,level=as.character(level))
})
p_missing_cat <- ggplot(missingness_cat_plotdata,aes(x=followup_aanwezig,y=percentage,fill=level)) +
  geom_col(position="fill") + facet_wrap(~variabele,ncol=1) +
  scale_y_continuous(labels=scales::label_percent(scale=1)) +
  labs(title="Categorische baselinekenmerken naar beschikbaarheid van follow-up",
       x=NULL,y="Percentage binnen follow-upgroep",fill=NULL) + theme_minimal(base_size=10)
ggsave("missingness_categorische_baselinekenmerken.png",p_missing_cat,width=8,height=8,dpi=300)

# Vergelijk de Deel 2-hoofdsubset met de overige patiënten uit het complete
# PwMS-cohort. De subset zit in het complete cohort, dus toetsen doen we tussen
# de subset en het complement; het complete cohort staat alleen ter context in
# de figuren en wordt niet als onafhankelijke groep getoetst.
baseline_subsetvergelijking <- ms_data_compleet %>%
  filter(TimePoint==1) %>% distinct(patient_id,.keep_all=TRUE) %>%
  mutate(subsetgroep=if_else(hoofdsubset_deel2,
                             "Hoofdanalyse-subset","Buiten hoofdsubset"))
if (!nrow(baseline_subsetvergelijking)) {
  stop("Geen baselinegegevens gevonden voor de subsetvergelijking.")
}

continue_subset_domeinen <- list(
  Demografie=c("age","diagdur","leeftijd_onset"),
  MRI=c("nMUCCA","nLesionVol","nTBV","nDGMV","Cortex_thickness","Brain_PAD"),
  Bloed=c("NFL","GFAP"),
  Uitkomsten=c("edss","HPT9","T25FWT")
)
labels_subset_vars <- c(age="Leeftijd",diagdur="Ziekteduur",
                        leeftijd_onset="Leeftijd bij onset",nMUCCA="nMUCCA",nLesionVol="nLV",
                        nTBV="nTBV",nDGMV="nDGMV",Cortex_thickness="Corticale dikte",
                        Brain_PAD="Brain-PAD",NFL="sNfL",GFAP="sGFAP",edss="EDSS",
                        HPT9="9-HPT",T25FWT="T25FWT")

subset_cont_tests <- list()
subset_cont_samenvattingen <- list()
subset_cont_plotdata <- list()
for (domein in names(continue_subset_domeinen)) {
  for (v in intersect(continue_subset_domeinen[[domein]],names(baseline_subsetvergelijking))) {
    d <- baseline_subsetvergelijking %>% filter(!is.na(.data[[v]]))
    d_in <- d %>% filter(hoofdsubset_deel2)
    d_out <- d %>% filter(!hoofdsubset_deel2)
    if (nrow(d_in)) subset_cont_samenvattingen[[paste(domein,v)]] <- d %>%
      group_by(subsetgroep) %>% summarise(
        domein=domein,variabele=v,label=unname(labels_subset_vars[v]),
        n_patienten=n_distinct(patient_id),n_observaties=n(),
        mediaan=median(.data[[v]],na.rm=TRUE),
        Q1=quantile(.data[[v]],.25,na.rm=TRUE),
        Q3=quantile(.data[[v]],.75,na.rm=TRUE),.groups="drop")
    test <- if (nrow(d_in)>=2 && nrow(d_out)>=2) tryCatch(
      suppressWarnings(wilcox.test(d_in[[v]],d_out[[v]],exact=FALSE,conf.int=TRUE)),
      error=function(e) NULL) else NULL
    subset_cont_tests[[paste(domein,v)]] <- tibble(
      domein=domein,variabele=v,label=unname(labels_subset_vars[v]),
      n_subset=n_distinct(d_in$patient_id),n_buiten_subset=n_distinct(d_out$patient_id),
      mediaan_subset=if(nrow(d_in)) median(d_in[[v]],na.rm=TRUE) else NA_real_,
      mediaan_buiten_subset=if(nrow(d_out)) median(d_out[[v]],na.rm=TRUE) else NA_real_,
      verschil_mediaan=mediaan_subset-mediaan_buiten_subset,
      p_value=if(is.null(test)) NA_real_ else test$p.value,
      HL_CI_low=if(is.null(test) || is.null(test$conf.int)) NA_real_ else unname(test$conf.int[1]),
      HL_CI_high=if(is.null(test) || is.null(test$conf.int)) NA_real_ else unname(test$conf.int[2]),
      toets="Wilcoxon rank-sum; subset versus complement; interval is Hodges-Lehmann shift")
    subset_cont_plotdata[[paste(domein,v)]] <- d %>% transmute(
      domein=domein,variabele=v,label=unname(labels_subset_vars[v]),
      patient_id,subsetgroep,waarde=.data[[v]])
  }
}
subset_cont_test_tabel <- bind_rows(subset_cont_tests) %>%
  mutate(p_adjusted_BH=p.adjust(p_value,method="BH"),
         n_patienten=n_subset+n_buiten_subset,n_observaties=n_subset+n_buiten_subset,
         selectie="Baseline; onafhankelijke vergelijking tussen hoofdsubset en complement; complete cohort wordt alleen beschrijvend getoond.")
subset_cont_samenvatting_tabel <- bind_rows(subset_cont_samenvattingen)
subset_cont_plot_long <- bind_rows(subset_cont_plotdata)

# Drie boxen: complete cohort ter context, subset en complement. Alleen de
# subset-versus-complementvergelijking heeft een onafhankelijke-groepen toets.
subset_cont_plot_long <- bind_rows(
  subset_cont_plot_long %>% mutate(plotgroep=subsetgroep),
  subset_cont_plot_long %>% mutate(plotgroep="Volledig cohort")
) %>% mutate(plotgroep=factor(plotgroep,levels=c(
  "Volledig cohort","Hoofdanalyse-subset","Buiten hoofdsubset")))
for (domein in names(continue_subset_domeinen)) {
  d_plot <- subset_cont_plot_long %>% filter(domein==!!domein)
  if (!nrow(d_plot)) next
  p_subset <- ggplot(d_plot,aes(x=plotgroep,y=waarde,fill=plotgroep)) +
    geom_boxplot(outlier.shape=NA,alpha=.65,show.legend=FALSE) +
    geom_jitter(width=.13,alpha=.18,size=.55,show.legend=FALSE) +
    facet_wrap(~label,scales="free_y",ncol=3) +
    labs(title=paste("Baselinekenmerken: volledig cohort, hoofdsubset en overige patiënten —",domein),
         x=NULL,y="Baselinewaarde") +
    theme_minimal(base_size=9) + theme(axis.text.x=element_text(angle=25,hjust=1))
  if (domein == "Uitkomsten") {
    p_subset <- p_subset + scale_y_continuous(
      trans=scales::pseudo_log_trans(base=10),
      breaks=c(0,5,10,20,30,40,50,60,70,80,90,100,150,200,300))
  }
  ggsave(paste0("missingness_subset_vs_cohort_",tolower(domein),".png"),
         p_subset,width=12,height=8,dpi=300)
}

# Categorische demografische kenmerken worden als percentages getoond en met
# Fisher of Monte-Carlo chi-kwadraat getoetst tussen subset en complement.
cat_subset_vars <- c("gender_bl","mstype_bl","therapyline_bl")
subset_cat_samenvatting <- purrr::map_dfr(intersect(cat_subset_vars,names(baseline_subsetvergelijking)),function(v) {
  baseline_subsetvergelijking %>% filter(!is.na(.data[[v]])) %>%
    count(subsetgroep,niveau=.data[[v]],name="n_patienten") %>%
    group_by(subsetgroep) %>% mutate(percentage=100*n_patienten/sum(n_patienten)) %>% ungroup() %>%
    mutate(variabele=v,n_observaties=n_patienten)
})
subset_cat_tests <- purrr::map_dfr(intersect(cat_subset_vars,names(baseline_subsetvergelijking)),function(v) {
  d <- baseline_subsetvergelijking %>% filter(!is.na(.data[[v]]))
  tab <- table(factor(d$subsetgroep,levels=c("Hoofdanalyse-subset","Buiten hoofdsubset")),d[[v]])
  tab <- tab[rowSums(tab)>0,colSums(tab)>0,drop=FALSE]
  n_in <- sum(d$hoofdsubset_deel2)
  n_out <- sum(!d$hoofdsubset_deel2)
  if (nrow(tab)<2 || ncol(tab)<2) return(tibble(variabele=v,
                                                n_subset=n_in,n_buiten_subset=n_out,n_patienten=n_in+n_out,n_observaties=n_in+n_out,
                                                p_value=NA_real_,toets="Niet toetsbaar: minder dan twee niveaus",
                                                selectie="Baseline; onafhankelijke vergelijking tussen hoofdsubset en complement."))
  fisher_ok <- all(dim(tab)==c(2,2))
  tst <- tryCatch(if (fisher_ok) fisher.test(tab) else
    chisq.test(tab,simulate.p.value=TRUE,B=10000),error=function(e) NULL)
  tibble(variabele=v,n_subset=sum(tab["Hoofdanalyse-subset",]),
         n_buiten_subset=sum(tab["Buiten hoofdsubset",]),
         n_patienten=sum(tab),n_observaties=sum(tab),
         p_value=if(is.null(tst)) NA_real_ else tst$p.value,
         toets=if(fisher_ok) "Fisher exact; subset versus complement" else
           "Chi-kwadraat Monte-Carlo; subset versus complement",
         selectie="Baseline; onafhankelijke vergelijking tussen hoofdsubset en complement.")
}) %>% mutate(p_adjusted_BH=p.adjust(p_value,method="BH"))
p_subset_cat <- ggplot(subset_cat_samenvatting,
                       aes(x=subsetgroep,y=percentage,fill=niveau)) +
  geom_col(position="fill") + facet_wrap(~variabele,ncol=1) +
  scale_y_continuous(labels=scales::label_percent(scale=1)) +
  labs(title="Categorische demografie: hoofdsubset en overige patiënten",
       x=NULL,y="Percentage binnen groep",fill=NULL) + theme_minimal(base_size=10)
ggsave("missingness_subset_vs_cohort_demografie_categorisch.png",p_subset_cat,
       width=8,height=8,dpi=300)

write_xlsx(list("Continue toetsen"=subset_cont_test_tabel,
                "Continue groepssamenvattingen"=subset_cont_samenvatting_tabel,
                "Categorische toetsen"=subset_cat_tests,
                "Categorische groepssamenvattingen"=subset_cat_samenvatting,
                "Toelichting"=tibble(tekst="Complete cohort is hoofdsubset plus complement. Boxplots tonen alle drie beschrijvend; p-waarden toetsen alleen de onafhankelijke groepen hoofdsubset versus complement.",
                                     continue_toets="Wilcoxon rank-sum met BH-correctie over continue variabelen.",
                                     categorische_toets="Fisher exact voor 2x2-tabellen; anders chi-kwadraat met Monte-Carlo p-waarde; BH-correctie.")),
           "missingness_verschil_hoofdsubset_vs_cohort.xlsx")

#---------------------------------------------------------------------
# 7. Veranderingscorrelaties, progressie BL-FU2, baselinegroepstoetsen en figuren ####
set.seed(20261008)
#
# Veranderingscorrelaties blijven BL-FU1 beschrijven. Progressieaantallen en
# progressorgroepen komen uitsluitend uit baseline t.o.v. FU2, via de centrale
# progressie_bl_fu2-definitie bovenaan.
#
# Voor de biomarkers/MRI-maten wordt de verandering berekend met de ruwe
# waarden (niet de baseline-gestandaardiseerde variabelen), zodat Δ een
# verandering in de oorspronkelijke meeteenheid betekent.

raw_predictoren <- c(
  NFL = "NFL",
  GFAP = "GFAP",
  nMUCCA = "nMUCCA",
  nLesionVol = "nLesionVol",
  nTBV = "nTBV",
  nDGMV = "nDGMV",
  Cortex_thickness = "Cortex_thickness",
  Brain_PAD = "Brain_PAD"
)

delta_resultaten <- list()

for (predictor_label in names(raw_predictoren)) {
  
  predictor_raw <- raw_predictoren[[predictor_label]]
  
  delta_pred <- ms_data_compleet %>%
    filter(TimePoint %in% c(1, 2)) %>%
    select(patient_id, TimePoint, all_of(predictor_raw), tijd_jaren_bl) %>%
    pivot_wider(
      names_from = TimePoint,
      values_from = c(all_of(predictor_raw), tijd_jaren_bl),
      names_glue = "{.value}_TP{TimePoint}"
    ) %>%
    filter(!is.na(.data[[paste0(predictor_raw,"_TP1")]]),
           !is.na(.data[[paste0(predictor_raw,"_TP2")]]),
           tijd_jaren_bl_TP2>tijd_jaren_bl_TP1) %>%
    mutate(delta_predictor=(.data[[paste0(predictor_raw,"_TP2")]]-
                              .data[[paste0(predictor_raw,"_TP1")]])/
             (tijd_jaren_bl_TP2-tijd_jaren_bl_TP1))
  
  for (outcome in uitkomsten) {
    
    delta_out <- ms_data_compleet %>%
      filter(TimePoint %in% c(1, 2)) %>%
      select(patient_id, TimePoint, all_of(outcome), tijd_jaren_bl) %>%
      pivot_wider(
        names_from = TimePoint,
        values_from = c(all_of(outcome), tijd_jaren_bl),
        names_glue = "{.value}_TP{TimePoint}"
      ) %>%
      filter(!is.na(.data[[paste0(outcome,"_TP1")]]),
             !is.na(.data[[paste0(outcome,"_TP2")]]),
             tijd_jaren_bl_TP2>tijd_jaren_bl_TP1) %>%
      mutate(delta_outcome=(.data[[paste0(outcome,"_TP2")]]-
                              .data[[paste0(outcome,"_TP1")]])/
               (tijd_jaren_bl_TP2-tijd_jaren_bl_TP1))
    
    delta_data <- inner_join(
      delta_pred,
      delta_out,
      by = "patient_id"
    )
    
    if (nrow(delta_data) < 10) next
    
    cor_test <- tryCatch(
      cor.test(
        delta_data$delta_predictor,
        delta_data$delta_outcome,
        method = "spearman", exact=FALSE
      ),
      error = function(e) NULL
    )
    
    if (is.null(cor_test)) next
    
    delta_resultaten[[paste(predictor_label, outcome)]] <- tibble(
      predictor = predictor_label,
      uitkomst = outcome,
      n_patienten = nrow(delta_data),
      rho = unname(cor_test$estimate),
      conf.low = NA_real_,
      conf.high = NA_real_,
      p.value = cor_test$p.value
    )
    
    
  }
}

delta_tabel <- bind_rows(delta_resultaten)

if (nrow(delta_tabel) > 0) {
  delta_tabel <- delta_tabel %>%
    mutate(p_adjusted = p.adjust(p.value, method = "BH"))
  
  print(delta_tabel)
  write_xlsx(
    delta_tabel,
    "aanvullend_delta_correlaties_BL_FU1.xlsx"
  )
}

# Progressie-overzicht op basis van baseline t.o.v. FU2.
progressie_componenten <- tibble(
  uitkomst = c("EDSS", "9-HPT", "T25FWT"),
  flag = c("progressie_edss", "progressie_9hpt", "progressie_t25fwt")
) %>% rowwise() %>% mutate(
  n_beoordeelbaar = sum(!is.na(progressie_bl_fu2[[flag]])),
  n_progressie = sum(progressie_bl_fu2[[flag]] %in% TRUE, na.rm = TRUE),
  percentage = if_else(n_beoordeelbaar > 0, 100 * n_progressie / n_beoordeelbaar, NA_real_)
) %>% ungroup() %>% select(-flag)

# De gevraagde losse componenten, geen progressie en alle-drie-composiet worden
# als overlappende indicatoren geteld; ook minstens-één-composiet is toegevoegd.
progressie_kern <- tibble(
  groep = c("Geen progressie", "EDSS", "9-HPT", "T25FWT", "Minstens één (composiet)", "Progressie in alle drie de maten"),
  n = c(
    sum(progressie_bl_fu2$alle_componenten_bekend & progressie_bl_fu2$n_progressiedomeinen == 0, na.rm = TRUE),
    sum(progressie_bl_fu2$progressie_edss %in% TRUE, na.rm = TRUE),
    sum(progressie_bl_fu2$progressie_9hpt %in% TRUE, na.rm = TRUE),
    sum(progressie_bl_fu2$progressie_t25fwt %in% TRUE, na.rm = TRUE),
    sum(progressie_bl_fu2$progressie_composiet_any %in% TRUE, na.rm = TRUE),
    sum(progressie_bl_fu2$progressie_alle_drie %in% TRUE, na.rm = TRUE)
  ),
  n_beoordeelbaar = c(
    sum(progressie_bl_fu2$alle_componenten_bekend, na.rm = TRUE),
    sum(!is.na(progressie_bl_fu2$progressie_edss)),
    sum(!is.na(progressie_bl_fu2$progressie_9hpt)),
    sum(!is.na(progressie_bl_fu2$progressie_t25fwt)),
    sum(progressie_bl_fu2$alle_componenten_bekend, na.rm = TRUE),
    sum(progressie_bl_fu2$alle_componenten_bekend, na.rm = TRUE)
  )
) %>% mutate(percentage = 100 * n / n_beoordeelbaar)
# Exclusieve, onderling uitsluitende patronen met de vaste groepsnamen.
progressie_patronen_patient <- progressie_bl_fu2 %>%
  filter(alle_componenten_bekend) %>%
  mutate(combinatie=factor(progressie_groep, levels=progressie_groep_levels))
patroon_volgorde <- progressie_groep_levels
progressie_groepen <- progressie_patronen_patient %>%
  mutate(combinatie=factor(combinatie, levels=patroon_volgorde)) %>%
  count(combinatie, name="n") %>%
  complete(combinatie=factor(patroon_volgorde, levels=patroon_volgorde), fill=list(n=0)) %>%
  mutate(combinatie=factor(combinatie, levels=patroon_volgorde),
         percentage=100*n/sum(n)) %>% arrange(combinatie)
progressie_aantallen_tabel <- progressie_groepen %>%
  mutate(`Progressiepatroon`=as.character(combinatie),
         `Patiënten (n)`=n,
         `Percentage (%)`=round(percentage, 1)) %>%
  select(`Progressiepatroon`, `Patiënten (n)`, `Percentage (%)`)
progressie_patronen <- progressie_patronen_patient %>%
  count(combinatie, name="n") %>% mutate(percentage=100*n/sum(n))

progressie_plot <- ggplot(progressie_groepen, aes(x = combinatie, y = n, fill = combinatie)) +
  geom_col(show.legend = FALSE) + geom_text(aes(label = n), vjust = -0.25) +
  labs(title = "Patiënten per progressiepatroon van baseline tot FU2", x = NULL, y = "Patiënten") +
  theme_minimal() + theme(axis.text.x = element_text(angle = 25, hjust = 1))
ggsave("aantallen_progressiepatronen_BL_FU2.png", progressie_plot, width = 11, height = 5, dpi = 300)

# Baselinekenmerken per exclusieve progressiegroep; statistische vergelijking
# is exploratief en beperkt tot patiënten met alle drie FU2-uitkomsten.
baseline_progressie <- ms_data_compleet %>% filter(TimePoint == 1) %>%
  select(patient_id, age, diagdur, leeftijd_onset, gender_bl, mstype_bl, therapyline_bl,
         edss, HPT9, T25FWT, NFL, GFAP, nMUCCA, nLesionVol, nTBV, nDGMV,
         Cortex_thickness, Brain_PAD, all_of(predictoren)) %>%
  inner_join(progressie_bl_fu2 %>% filter(alle_componenten_bekend) %>%
               select(patient_id, progressie_groep), by = "patient_id") %>%
  mutate(progressie_groep = factor(progressie_groep, levels = progressie_groep_levels))
continue_vars <- c("age", "diagdur", "leeftijd_onset", "edss", "HPT9", "T25FWT", "NFL", "GFAP", "nMUCCA", "nLesionVol", "nTBV", "nDGMV", "Cortex_thickness", "Brain_PAD")
baseline_predictor_vars <- predictoren
cat_vars <- c("gender_bl", "mstype_bl", "therapyline_bl")
baseline_overzicht <- list(); groepstoetsen <- list()
for (v in intersect(continue_vars, names(baseline_progressie))) {
  baseline_overzicht[[v]] <- baseline_progressie %>% group_by(progressie_groep) %>%
    summarise(Variabele = v, Type = "Mediaan (IQR)", N = sum(!is.na(.data[[v]])),
              Waarde = if (all(is.na(.data[[v]]))) "-" else sprintf("%.3g (%.3g–%.3g)", median(.data[[v]], na.rm=TRUE), quantile(.data[[v]], .25, na.rm=TRUE), quantile(.data[[v]], .75, na.rm=TRUE)), .groups="drop")
  d <- baseline_progressie %>% filter(!is.na(.data[[v]]), !is.na(progressie_groep))
  p <- tryCatch(kruskal.test(x=d[[v]], g=d$progressie_groep)$p.value, error=function(e) NA_real_)
  groepstoetsen[[v]] <- tibble(Variabele=v, Test="Kruskal-Wallis", p.value=p)
}
for (v in intersect(cat_vars, names(baseline_progressie))) {
  tab <- table(droplevels(baseline_progressie$progressie_groep), baseline_progressie[[v]], useNA="no")
  baseline_overzicht[[v]] <- as.data.frame(tab) %>% as_tibble() %>%
    group_by(Var1) %>% mutate(N_groep=sum(Freq), Waarde=sprintf("%s: %d (%.1f%%)", Var2, Freq, 100*Freq/N_groep)) %>%
    summarise(Variabele=v, Type="n (%)", N=first(N_groep), Waarde=paste(Waarde, collapse="; "), .groups="drop") %>%
    rename(progressie_groep=Var1)
  p <- tryCatch(suppressWarnings(chisq.test(tab, simulate.p.value=TRUE, B=10000)$p.value), error=function(e) NA_real_)
  groepstoetsen[[v]] <- tibble(Variabele=v, Test="Chi-kwadraat (Monte-Carlo)", p.value=p)
}
baseline_progressie_tabel <- bind_rows(baseline_overzicht)
groepstoetsen_tabel <- bind_rows(groepstoetsen) %>% mutate(p_adjusted_BH=p.adjust(p.value, method="BH"))


# Voor categorische kenmerken: paargewijze Monte-Carlo chi-kwadraattoetsen.
maak_pairwise_categorisch <- function(data, variabele) {
  d <- data %>% filter(!is.na(.data[[variabele]]), !is.na(progressie_groep))
  groepen <- intersect(progressie_groep_levels, unique(as.character(d$progressie_groep)))
  if (length(groepen) < 2) return(tibble())
  paren <- combn(groepen, 2, simplify=FALSE)
  purrr::map_dfr(paren, function(paar) {
    sub <- d %>% filter(as.character(progressie_groep) %in% paar)
    tab <- table(factor(as.character(sub$progressie_groep), levels=paar), sub[[variabele]])
    tab <- tab[, colSums(tab) > 0, drop=FALSE]
    if (ncol(tab) < 2 || any(rowSums(tab) == 0)) return(tibble())
    test <- tryCatch(suppressWarnings(chisq.test(tab, simulate.p.value=TRUE, B=10000)),
                     error=function(e) NULL)
    if (is.null(test)) return(tibble())
    tibble(Variabele=variabele, Groep_1=paar[1], n_1=sum(tab[1,]),
           Groep_2=paar[2], n_2=sum(tab[2,]), p.value=test$p.value)
  }) %>% mutate(p_adjusted_BH=p.adjust(p.value, method="BH"))
}

significante_continue <- groepstoetsen_tabel %>%
  filter(Variabele %in% continue_vars, !is.na(p_adjusted_BH), p_adjusted_BH < 0.05) %>% pull(Variabele)
significante_cat <- groepstoetsen_tabel %>%
  filter(Variabele %in% cat_vars, !is.na(p_adjusted_BH), p_adjusted_BH < 0.05) %>% pull(Variabele)

# ANOVA en Tukey-post-hoc voor baselinepredictoren (exploratief).
# De tabel vermeldt de groepsgrootte per predictor; Tukey vergelijkt alle paren.
anova_predictor_resultaten <- list()
tukey_predictor_resultaten <- list()
for (v in intersect(baseline_predictor_vars, names(baseline_progressie))) {
  d_anova <- baseline_progressie %>%
    filter(!is.na(.data[[v]]), !is.na(progressie_groep)) %>%
    mutate(progressie_groep=droplevels(progressie_groep))
  ns <- d_anova %>% count(progressie_groep, name="n_patienten")
  if (nrow(d_anova) < 3 || n_distinct(d_anova$progressie_groep) < 2) next
  fit_aov <- tryCatch(aov(reformulate("progressie_groep", response=v), data=d_anova),
                      error=function(e) NULL)
  if (is.null(fit_aov)) next
  av <- summary(fit_aov)[[1]]
  anova_predictor_resultaten[[v]] <- tibble(
    predictor=v, n_patienten=nrow(d_anova), groepsgroottes=paste0(ns$progressie_groep, " n=", ns$n_patienten, collapse="; "),
    F=av[1,"F value"], p.value=av[1,"Pr(>F)"])
  tk <- tryCatch(TukeyHSD(fit_aov, "progressie_groep")[["progressie_groep"]],
                 error=function(e) NULL)
  if (!is.null(tk)) tukey_predictor_resultaten[[v]] <- as.data.frame(tk) %>%
    tibble::rownames_to_column("vergelijking") %>% as_tibble() %>%
    mutate(predictor=v, .before=1)
}
anova_predictor_tabel <- bind_rows(anova_predictor_resultaten)
if (nrow(anova_predictor_tabel)) {
  anova_predictor_tabel <- anova_predictor_tabel %>% mutate(p_adjusted_BH=p.adjust(p.value, method="BH"))
} else anova_predictor_tabel <- tibble(predictor=character(),n_patienten=integer(),
                                       groepsgroottes=character(),F=double(),p.value=double(),p_adjusted_BH=double())
tukey_predictor_tabel <- bind_rows(tukey_predictor_resultaten)
if (nrow(tukey_predictor_tabel)) {
  tukey_predictor_tabel <- tukey_predictor_tabel %>% group_by(predictor) %>%
    mutate(p_adjusted_BH=p.adjust(`p adj`, method="BH")) %>% ungroup()
} else tukey_predictor_tabel <- tibble(predictor=character(),vergelijking=character(),
                                       diff=double(),lwr=double(),upr=double(),`p adj`=double(),p_adjusted_BH=double())
if (nrow(anova_predictor_tabel)) {
  anova_plotdata <- baseline_progressie %>%
    select(progressie_groep, all_of(baseline_predictor_vars)) %>%
    pivot_longer(all_of(baseline_predictor_vars), names_to="predictor", values_to="waarde") %>%
    filter(!is.na(waarde)) %>%
    mutate(predictor_label=unname(label_predictor[predictor]))
  p_anova_baseline <- ggplot(anova_plotdata, aes(x=progressie_groep, y=waarde)) +
    geom_boxplot(outlier.shape=NA, fill="#B9D5E8", color="#315A78") +
    geom_jitter(width=.16, alpha=.35, size=.8) +
    facet_wrap(~predictor_label, scales="free_y", ncol=2) +
    labs(title="Baselinepredictoren per progressiegroep (BL–FU2)",
         x=NULL, y="Gestandaardiseerde predictorwaarde") +
    theme_minimal(base_size=10) +
    theme(axis.text.x=element_text(angle=45, hjust=1, size=7))
  ggsave("anova_tukey_baselinepredictoren_progressiegroepen.png", p_anova_baseline,
         width=13, height=10, dpi=300)
}

# Alle baselineprofielen gebruiken dezelfde acht exclusieve progressiegroepen.
progressie_overlap <- baseline_progressie %>% rename(progressiegroep=progressie_groep)

variabele_groepen <- c(
  age="Demografische kenmerken", diagdur="Demografische kenmerken",
  leeftijd_onset="Demografische kenmerken", gender_bl="Demografische kenmerken",
  mstype_bl="Demografische kenmerken", therapyline_bl="Demografische kenmerken",
  edss="Uitkomstmaten", HPT9="Uitkomstmaten", T25FWT="Uitkomstmaten",
  nMUCCA="MRI-waarden", nLesionVol="MRI-waarden", nTBV="MRI-waarden",
  nDGMV="MRI-waarden", Cortex_thickness="MRI-waarden", Brain_PAD="MRI-waarden",
  NFL="Bloedwaarden", GFAP="Bloedwaarden")
variabele_labels <- c(
  age="Leeftijd (jaar)", diagdur="Ziekteduur (jaar)",
  leeftijd_onset="Leeftijd bij onset (jaar)", gender_bl="Geslacht", mstype_bl="MS-type",
  therapyline_bl="Behandellijn", edss="EDSS", HPT9="9-HPT (seconden)",
  T25FWT="T25FWT (seconden)", nMUCCA="nMUCCA (mm²/cm)",
  nLesionVol="nLV", nTBV="nTBV (L/L eTIV)",
  nDGMV="nDGMV (L/L eTIV)", Cortex_thickness="Corticale dikte (mm)",
  Brain_PAD="Brain-PAD (jaar)", NFL="sNfL (pg/mL)", GFAP="sGFAP (pg/mL)")
continue_overlap <- continue_vars
categorical_overlap <- cat_vars
overlap_continuous <- progressie_overlap %>%
  pivot_longer(all_of(continue_overlap), names_to="Variabele", values_to="waarde") %>%
  group_by(progressiegroep, Variabele) %>%
  summarise(N=sum(!is.na(waarde)),
            Samenvatting=if (all(is.na(waarde))) "-" else sprintf("%.3g (%.3g–%.3g)",
                                                                  median(waarde, na.rm=TRUE), quantile(waarde, .25, na.rm=TRUE),
                                                                  quantile(waarde, .75, na.rm=TRUE)),
            Mediaan=if (all(is.na(waarde))) NA_real_ else median(waarde, na.rm=TRUE),
            .groups="drop")
overlap_categorical <- progressie_overlap %>%
  mutate(across(all_of(categorical_overlap), as.character)) %>%
  pivot_longer(all_of(categorical_overlap), names_to="Variabele", values_to="waarde") %>%
  filter(!is.na(waarde)) %>% count(progressiegroep, Variabele, waarde, name="n") %>%
  group_by(progressiegroep, Variabele) %>%
  mutate(N=sum(n), Samenvatting=sprintf("%s: %d (%.1f%%)", waarde, n, 100*n/N)) %>%
  summarise(N=first(N), Samenvatting=paste(Samenvatting, collapse="; "),
            Mediaan=NA_real_, .groups="drop")
baseline_overlap_tabel <- bind_rows(overlap_continuous, overlap_categorical) %>%
  mutate(Categorie=unname(variabele_groepen[Variabele]),
         Variabele=unname(variabele_labels[Variabele])) %>%
  select(Categorie, Variabele, progressiegroep, N, Samenvatting) %>%
  arrange(factor(progressiegroep, levels=progressie_groep_levels), Categorie, Variabele)

# Heatmap: continue baselinevariabelen per exclusieve groep; categorische
# variabelen worden alleen in de tabel getoond.
baseline_overlap_heatmap <- overlap_continuous %>%
  mutate(Categorie=unname(variabele_groepen[Variabele])) %>%
  group_by(Variabele) %>%
  mutate(sd_groep=sd(Mediaan, na.rm=TRUE),
         z_groep=if (all(is.na(Mediaan)) || !is.finite(sd_groep[1]) || sd_groep[1]==0)
           rep(0, n()) else (Mediaan-mean(Mediaan, na.rm=TRUE))/sd_groep[1]) %>% ungroup() %>%
  mutate(progressiegroep=factor(progressiegroep, levels=progressie_groep_levels),
         Variabele=factor(unname(variabele_labels[as.character(Variabele)]),
                          levels=rev(unname(variabele_labels[continue_overlap]))))
p_overlap <- ggplot(baseline_overlap_heatmap, aes(x=progressiegroep, y=Variabele, fill=z_groep)) +
  geom_tile(color="white") +
  geom_text(aes(label=ifelse(is.na(Mediaan), "", format(round(Mediaan, 2), nsmall=2))), size=2.7) +
  facet_grid(Categorie ~ ., scales="free_y", space="free_y") +
  scale_fill_gradient2(low="#2166AC", mid="white", high="#B2182B", midpoint=0,
                       name="Gestandaardiseerde\ngroepsmediaan") +
  labs(title="Baselinekenmerken per overlappende progressiegroep (BL–FU2)", x=NULL, y=NULL) +
  theme_minimal() + theme(axis.text.x=element_text(angle=35, hjust=1, size=8), panel.grid=element_blank())
ggsave("baselinekenmerken_progressiegroepen_8categorieen.png", p_overlap,
       width=13, height=9, dpi=300)

# Boxplots met individuele waarnemingen: continue baselinekenmerken per groep.
# Elke variabele krijgt een eigen y-schaal; kenmerken worden per domein gesplitst.
baseline_continue_long <- baseline_progressie %>%
  pivot_longer(all_of(continue_vars), names_to="Variabele", values_to="Waarde") %>%
  filter(!is.na(Waarde), Variabele != "T25FWT") %>%
  mutate(Categorie=unname(variabele_groepen[Variabele]),
         Variabele=factor(unname(variabele_labels[Variabele]),
                          levels=unname(variabele_labels[continue_vars])))
for (cat_plot in unique(na.omit(baseline_continue_long$Categorie))) {
  plot_data <- baseline_continue_long %>% filter(Categorie == cat_plot)
  p_baseline_box <- ggplot(plot_data, aes(x=progressie_groep, y=Waarde)) +
    geom_boxplot(outlier.shape=NA, fill="#B9D5E8", color="#315A78", width=0.65) +
    geom_jitter(width=0.16, alpha=0.35, size=0.9, color="#263238") +
    facet_wrap(~Variabele, scales="free_y", ncol=3) +
    labs(title=paste("Baseline", tolower(cat_plot), "per progressiegroep (BL–FU2)"),
         x=NULL, y=NULL) +
    theme_minimal(base_size=10) +
    theme(axis.text.x=element_text(angle=45, hjust=1, size=7), panel.grid.minor=element_blank())
  bestandsnaam <- paste0("boxplot_baseline_", gsub("[^[:alnum:]]+", "_", tolower(cat_plot)),
                         "_progressiegroepen.png")
  fig_hoogte <- if (length(unique(plot_data$Variabele)) > 6) 8 else 6
  ggsave(bestandsnaam, p_baseline_box, width=13, height=fig_hoogte, dpi=300)
}
# T25FWT baseline apart uitgezet met een pseudo-log-as: de klinische waarden
# blijven behouden, terwijl de verdeling onder 100 seconden leesbaar blijft.
t25_bl_plot <- baseline_progressie %>% filter(!is.na(T25FWT))
p_t25_bl <- ggplot(t25_bl_plot, aes(x=progressie_groep, y=T25FWT)) +
  geom_boxplot(outlier.shape=NA, fill="#B9D5E8", color="#315A78") +
  geom_jitter(width=.16, alpha=.4, size=.9) +
  scale_y_continuous(trans=scales::pseudo_log_trans(base=10),
                     breaks=c(0,5,10,20,30,40,50,60,70,80,90,100,150,200,300)) +
  labs(title="T25FWT bij baseline per progressiegroep (BL–FU2)",
       x=NULL, y="T25FWT (seconden; pseudo-log-as)") +
  theme_minimal(base_size=10) + theme(axis.text.x=element_text(angle=45,hjust=1,size=7))
ggsave("boxplot_baseline_T25FWT_progressiegroepen_pseudolog.png", p_t25_bl,
       width=13, height=6, dpi=300)

# Verdelingen van categorische baselinekenmerken: elk segment toont het aandeel
# van een categorie binnen de betreffende progressiegroep.
baseline_cat_plot <- baseline_progressie %>%
  mutate(across(all_of(cat_vars), as.character)) %>%
  pivot_longer(all_of(cat_vars), names_to="Variabele", values_to="Niveau") %>%
  filter(!is.na(Niveau)) %>%
  count(progressie_groep, Variabele, Niveau, name="n") %>%
  mutate(Variabele=factor(unname(variabele_labels[Variabele]),
                          levels=unname(variabele_labels[cat_vars])))
p_baseline_cat <- ggplot(baseline_cat_plot,
                         aes(x=progressie_groep, y=n, fill=Niveau)) +
  geom_col(position="fill", color="white", linewidth=0.2) +
  facet_wrap(~Variabele, ncol=1) +
  scale_y_continuous(labels=scales::percent_format()) +
  labs(title="Categorische baselinekenmerken per progressiegroep (BL–FU2)",
       x=NULL, y="Percentage", fill=NULL) +
  theme_minimal(base_size=10) +
  theme(axis.text.x=element_text(angle=40, hjust=1, size=7), panel.grid.minor=element_blank())
ggsave("staafdiagram_baseline_categorisch_progressiegroepen.png", p_baseline_cat,
       width=13, height=9, dpi=300)

# Dezelfde exclusieve indeling wordt ook gebruikt voor de baselineheatmap.
baseline_exclusief_heat <- baseline_progressie %>%
  pivot_longer(all_of(continue_vars), names_to="Variabele", values_to="waarde") %>%
  group_by(progressie_groep, Variabele) %>%
  summarise(Mediaan=if (all(is.na(waarde))) NA_real_ else median(waarde, na.rm=TRUE), .groups="drop") %>%
  group_by(Variabele) %>%
  mutate(sd_groep=sd(Mediaan, na.rm=TRUE),
         z_groep=if (all(is.na(Mediaan)) || !is.finite(sd_groep[1]) || sd_groep[1]==0)
           rep(0, n()) else (Mediaan-mean(Mediaan, na.rm=TRUE))/sd_groep[1]) %>% ungroup() %>%
  mutate(Variabele=factor(unname(variabele_labels[Variabele]),
                          levels=rev(unname(variabele_labels[continue_vars]))))
p_exclusief <- ggplot(baseline_exclusief_heat, aes(x=progressie_groep, y=Variabele, fill=z_groep)) +
  geom_tile(color="white") +
  geom_text(aes(label=ifelse(is.na(Mediaan), "", format(round(Mediaan, 2), nsmall=2))), size=2.7) +
  scale_fill_gradient2(low="#2166AC", mid="white", high="#B2182B", midpoint=0,
                       name="Gestandaardiseerde\ngroepsmediaan") +
  labs(title="Baselinekenmerken per exclusief progressiepatroon (BL–FU2)", x=NULL, y=NULL) +
  theme_minimal() + theme(axis.text.x=element_text(angle=25, hjust=1), panel.grid=element_blank())
ggsave("baselinekenmerken_exclusieve_progressiegroepen.png", p_exclusief, width=13, height=9, dpi=300)

# Boxplotoverzichten van de verandering FU2 - baseline, gestratificeerd naar
# MS-type, DMT-type en geslacht. Deze categorische kenmerken staan niet op heatmaps.
categorien_baseline <- ms_data_compleet %>% filter(TimePoint == 1) %>%
  select(patient_id, mstype_bl, therapyline_bl, gender_bl) %>% distinct(patient_id, .keep_all=TRUE) %>%
  mutate(
    MS_type_plot = case_when(
      grepl("RR", as.character(mstype_bl), ignore.case=TRUE) ~ "RR",
      grepl("SP", as.character(mstype_bl), ignore.case=TRUE) ~ "SP",
      grepl("PP", as.character(mstype_bl), ignore.case=TRUE) ~ "PP",
      TRUE ~ NA_character_),
    DMT_type_plot = case_when(
      grepl("none|geen|no treatment|no dmt|untreated", as.character(therapyline_bl), ignore.case=TRUE) ~ "None",
      grepl("low|laag", as.character(therapyline_bl), ignore.case=TRUE) ~ "Low efficacy",
      grepl("high|hoog", as.character(therapyline_bl), ignore.case=TRUE) ~ "High efficacy",
      TRUE ~ NA_character_),
    Geslacht_plot = case_when(
      grepl("female|vrouw|^f$", as.character(gender_bl), ignore.case=TRUE) ~ "Vrouw",
      grepl("male|man|^m$", as.character(gender_bl), ignore.case=TRUE) ~ "Man",
      TRUE ~ NA_character_)
  ) %>% select(patient_id, MS_type_plot, DMT_type_plot, Geslacht_plot)

maak_delta_boxplot <- function(outcome, label, bestandsnaam) {
  delta_data <- ms_data_compleet %>% filter(TimePoint %in% c(1, 3)) %>%
    select(patient_id, TimePoint, all_of(outcome)) %>%
    pivot_wider(names_from=TimePoint, values_from=all_of(outcome),
                names_glue="{.value}_TP{TimePoint}") %>%
    filter(!is.na(.data[[paste0(outcome, "_TP1")]]),
           !is.na(.data[[paste0(outcome, "_TP3")]])) %>%
    mutate(delta= .data[[paste0(outcome, "_TP3")]] - .data[[paste0(outcome, "_TP1")]]) %>%
    left_join(categorien_baseline, by="patient_id") %>%
    pivot_longer(c(MS_type_plot, DMT_type_plot, Geslacht_plot),
                 names_to="kenmerk", values_to="categorie") %>%
    filter(!is.na(categorie)) %>%
    mutate(kenmerk=dplyr::recode(kenmerk,
                                 MS_type_plot="MS-type", DMT_type_plot="DMT-type", Geslacht_plot="Geslacht"),
           kenmerk=factor(kenmerk, levels=c("MS-type", "DMT-type", "Geslacht")),
           categorie=factor(categorie, levels=c("RR", "SP", "PP", "None",
                                                "Low efficacy", "High efficacy", "Man", "Vrouw")))
  if (nrow(delta_data) == 0) {
    warning("Geen complete baseline-FU2-paren beschikbaar voor ", outcome)
    return(invisible(NULL))
  }
  p <- ggplot(delta_data, aes(x=categorie, y=delta)) +
    geom_boxplot(outlier.shape=NA, fill="#9ECAE1", color="#22577A", na.rm=TRUE) +
    geom_jitter(width=.15, alpha=.45, size=1.5, color="#333333", na.rm=TRUE) +
    facet_wrap(~kenmerk, scales="free_x", nrow=1) +
    labs(title=paste("Verandering in", label, "per baselinekenmerk (BL–FU2)"),
         x=NULL, y=paste0("Verandering in ", label)) +
    theme_minimal(base_size=11) +
    theme(axis.text.x=element_text(angle=25, hjust=1), panel.grid.minor=element_blank())
  if (outcome %in% c("HPT9", "T25FWT")) {
    p <- p + scale_y_continuous(trans=scales::pseudo_log_trans(base=10),
                                breaks=c(-300,-200,-100,-50,-20,-10,0,10,20,50,100,200,300))
  }
  ggsave(bestandsnaam, p, width=12, height=5, dpi=300)
  invisible(p)
}
maak_delta_boxplot("edss", "EDSS", "boxplots_delta_EDSS_BL_FU2_per_subgroep.png")
maak_delta_boxplot("HPT9", "9-HPT (seconden)", "boxplots_delta_9HPT_BL_FU2_per_subgroep.png")
maak_delta_boxplot("T25FWT", "T25FWT (seconden)", "boxplots_delta_T25FWT_BL_FU2_per_subgroep.png")

write_xlsx(list("Progressie-indicatoren"=progressie_kern,
                "Componenten"=progressie_componenten,
                "Exclusieve patronen"=progressie_aantallen_tabel,
                "8 exacte combinaties"=progressie_patronen,
                "Baseline per groep"=baseline_progressie_tabel,
                "Groepsvergelijkingen"=groepstoetsen_tabel,
                "ANOVA baselinepredictoren"=anova_predictor_tabel,
                "Tukey baselinepredictoren"=tukey_predictor_tabel,
                "Baseline 8 groepen"=baseline_overlap_tabel),
           "progressie_aantallen_en_baseline_BL_FU2.xlsx")


#---------------------------------------------------------------------
# 8. Jaarlijkse predictorveranderingen en correlaties met uitkomsten ####
fu2_tijden <- ms_data_compleet %>% filter(TimePoint == 3) %>%
  select(patient_id, tijd_fu2_jaren=tijd_jaren_bl) %>% distinct(patient_id, .keep_all=TRUE)

# Delta-correlaties gebruiken Spearman-rho en veranderingen per jaar.
# sNfL en sGFAP worden op de log2-schaal vergeleken; overige maten op ruwe schaal.
# Verband tussen jaarlijkse predictorverandering en uitkomstverandering.
# Correlaties zijn exploratief en gebruiken Spearman-rho.
delta_lineair_resultaten <- list()

for (predictor_label in names(raw_predictoren)) {
  predictor_raw <- raw_predictoren[[predictor_label]]
  
  pred <- ms_data_compleet %>%
    filter(TimePoint %in% c(1, 2)) %>%
    select(patient_id, TimePoint, all_of(predictor_raw), tijd_jaren_bl) %>%
    pivot_wider(names_from = TimePoint,
                values_from = c(all_of(predictor_raw), tijd_jaren_bl),
                names_glue = "{.value}_TP{TimePoint}") %>%
    filter(!is.na(.data[[paste0(predictor_raw,"_TP1")]]),
           !is.na(.data[[paste0(predictor_raw,"_TP2")]]),
           is.finite(tijd_jaren_bl_TP2-tijd_jaren_bl_TP1),
           tijd_jaren_bl_TP2>tijd_jaren_bl_TP1,
           if (!predictor_raw %in% c("NFL","GFAP")) TRUE else
             .data[[paste0(predictor_raw,"_TP1")]]>0 & .data[[paste0(predictor_raw,"_TP2")]]>0) %>%
    mutate(delta_predictor = if (predictor_raw %in% c("NFL","GFAP"))
      (log2(.data[[paste0(predictor_raw,"_TP2")]])-log2(.data[[paste0(predictor_raw,"_TP1")]])) /
        (tijd_jaren_bl_TP2-tijd_jaren_bl_TP1) else
          (.data[[paste0(predictor_raw,"_TP2")]]-.data[[paste0(predictor_raw,"_TP1")]]) /
        (tijd_jaren_bl_TP2-tijd_jaren_bl_TP1),
      delta_predictor_schaal=if (predictor_raw %in% c("NFL","GFAP")) "log2-verandering per jaar" else "ruwe verandering per jaar") %>%
    select(patient_id, delta_predictor, delta_predictor_schaal)
  
  for (outcome in uitkomsten) {
    out <- ms_data_compleet %>%
      filter(TimePoint %in% c(1, 2, 3)) %>%
      select(patient_id, TimePoint, all_of(outcome), tijd_jaren_bl) %>%
      pivot_wider(names_from = TimePoint,
                  values_from = c(all_of(outcome), tijd_jaren_bl),
                  names_glue = "{.value}_TP{TimePoint}")
    
    # FU1 -> FU2: alleen patiënten met beide follow-ups.
    d_fu1_fu2 <- pred %>%
      inner_join(out, by = "patient_id") %>%
      filter(!is.na(.data[[paste0(outcome,"_TP2")]]), !is.na(.data[[paste0(outcome,"_TP3")]]),
             tijd_jaren_bl_TP3>tijd_jaren_bl_TP2) %>%
      mutate(delta_outcome = (.data[[paste0(outcome,"_TP3")]]-.data[[paste0(outcome,"_TP2")]]) /
               (tijd_jaren_bl_TP3-tijd_jaren_bl_TP2), progressie = NA)
    
    # BL -> FU2 verandering; progressiestatus volgt de centrale BL-FU2-definitie.
    flag <- switch(outcome, edss = "progressie_edss", HPT9 = "progressie_9hpt", T25FWT = "progressie_t25fwt")
    d_bl_fu2 <- pred %>%
      inner_join(out, by = "patient_id") %>%
      filter(!is.na(.data[[paste0(outcome,"_TP1")]]), !is.na(.data[[paste0(outcome,"_TP3")]]),
             tijd_jaren_bl_TP3>tijd_jaren_bl_TP1) %>%
      mutate(delta_outcome = (.data[[paste0(outcome,"_TP3")]]-.data[[paste0(outcome,"_TP1")]]) /
               (tijd_jaren_bl_TP3-tijd_jaren_bl_TP1)) %>%
      left_join(progressie_bl_fu2 %>% select(patient_id, progressie = all_of(flag)), by = "patient_id")
    d_bl_fu2 <- d_bl_fu2 %>% left_join(fu2_tijden,by="patient_id")
    
    for (venster in c("FU1_FU2", "BL_FU2")) {
      d <- if (venster == "FU1_FU2") d_fu1_fu2 else d_bl_fu2
      if (nrow(d) < 10) next
      
      cor_test <- tryCatch(
        cor.test(d$delta_predictor, d$delta_outcome, method = "spearman", exact=FALSE),
        error = function(e) NULL
      )
      if (!is.null(cor_test)) {
        delta_lineair_resultaten[[paste(predictor_label, outcome, venster)]] <- tibble(
          predictor = predictor_label,
          uitkomst = outcome,
          periode = venster,
          n_patienten = nrow(d),
          predictor_delta_schaal=first(d$delta_predictor_schaal),
          rho = unname(cor_test$estimate),
          conf.low = NA_real_,
          conf.high = NA_real_,
          p.value = cor_test$p.value
        )
      }
      
    }
  }
}

delta_lineair_tabel <- bind_rows(delta_lineair_resultaten)
if (nrow(delta_lineair_tabel) > 0) {
  delta_lineair_tabel <- delta_lineair_tabel %>%
    mutate(p_adjusted = p.adjust(p.value, method = "BH"))
  print(delta_lineair_tabel)
  write_xlsx(delta_lineair_tabel, "aanvullend_delta_verband_FU1_FU2_BL_FU2.xlsx")
}

#---------------------------------------------------------------------
# 9. Gevoeligheidsanalyse covariaten ####
#
# Specifiek model: nLesionVol -> EDSS.
# Het volledige model wordt vergeleken met modellen waarin telkens één
# covariaat wordt verwijderd. Daarnaast wordt een model zonder leeftijd_onset
# getest vanwege de mogelijke overlap met leeftijd.

covariaten_volledig <- c("leeftijd_onset_bl_c", "leeftijd_bl_c", "mstype_bl", "therapyline_bl", "gender_bl")

edss_nlv_data <- filter_hoofd(ms_data_compleet, "nLesionVol_std", "edss")

covar_scenarios <- list(
  volledig = covariaten_volledig,
  zonder_leeftijd_onset = setdiff(covariaten_volledig, "leeftijd_onset_bl_c"),
  zonder_leeftijd = setdiff(covariaten_volledig, "leeftijd_bl_c"),
  zonder_mstype = setdiff(covariaten_volledig, "mstype_bl"),
  zonder_therapyline = setdiff(covariaten_volledig, "therapyline_bl"),
  zonder_gender = setdiff(covariaten_volledig, "gender_bl"),
  alleen_leeftijd_en_gender = c("leeftijd_bl_c", "gender_bl")
)

covar_resultaten <- list()
for (naam in names(covar_scenarios)) {
  cv <- covar_scenarios[[naam]]
  rhs <- if (length(cv)) paste(cv, collapse = " + ") else "1"
  f <- as.formula(paste0(
    "edss ~ tijd_jaren_bl * nLesionVol_std + ", rhs,
    " + (1 + tijd_jaren_bl | patient_id)"
  ))
  fs <- as.formula(paste0(
    "edss ~ tijd_jaren_bl * nLesionVol_std + ", rhs,
    " + (1 | patient_id)"
  ))
  m <- draai_lmm(edss_nlv_data, f, fs)
  if (!is.null(m$model)) {
    co <- tidy(m$model, effects = "fixed", conf.int = TRUE) %>%
      filter(term == "tijd_jaren_bl:nLesionVol_std")
    if (nrow(co) == 1) {
      covar_resultaten[[naam]] <- co %>%
        transmute(scenario = naam, estimate, conf.low, conf.high,
                  p.value, model_type = m$model_type,
                  n_patienten = n_model_patienten(m$model),
                  n_observaties = n_model_observaties(m$model))
    }
  }
}

covar_tabel <- bind_rows(covar_resultaten)
if (nrow(covar_tabel) > 0) {
  print(covar_tabel)
  write_xlsx(covar_tabel, "aanvullend_covariaten_sensitiviteit_EDSS_nLV.xlsx")
}

#---------------------------------------------------------------------
# 10. LMM's met MS-type × tijd en DMT-type × tijd, zonder biomarkerpredictor ####
#
# Basismodellen met alleen tijd × MS-type of tijd × DMT en dezelfde overige
# covariaten als in de primaire LMM. De uitkomsten worden hieronder als
# groepshellingen en rechtstreekse paarverschillen gerapporteerd.

schat_groepshellingen <- function(model, factornaam) {
  mf <- model.frame(model)
  if (!factornaam %in% names(mf) || !"tijd_jaren_bl" %in% names(mf)) return(list(hellingen=tibble(),paren=tibble()))
  levels_factor <- levels(droplevels(mf[[factornaam]]))
  beta <- lme4::fixef(model); V <- as.matrix(vcov(model))
  tt <- delete.response(terms(nobars_veilig(formula(model))))
  basis <- mf[1, , drop=FALSE]
  L_lijst <- list()
  hellingen <- bind_rows(lapply(levels_factor, function(lev) {
    nd0 <- basis; nd1 <- basis
    nd0[[factornaam]] <- factor(lev, levels=levels(mf[[factornaam]]))
    nd1[[factornaam]] <- factor(lev, levels=levels(mf[[factornaam]]))
    nd0$tijd_jaren_bl <- 0; nd1$tijd_jaren_bl <- 1
    X0 <- model.matrix(tt, nd0)[, names(beta), drop=FALSE]
    X1 <- model.matrix(tt, nd1)[, names(beta), drop=FALSE]
    L <- as.numeric(X1[1,]-X0[1,]); names(L) <- names(beta)
    L_lijst[[lev]] <<- L
    est <- sum(L*beta); se <- sqrt(as.numeric(t(L) %*% V %*% L))
    tibble(niveau=lev, n_patienten=n_distinct(mf$patient_id[mf[[factornaam]]==lev]),
           helling=est, SE=se, conf.low=est-qnorm(.975)*se,
           conf.high=est+qnorm(.975)*se, p.value=2*pnorm(-abs(est/se)),
           methode="Wald-benadering")
  }))
  paren <- if (length(levels_factor)>=2) purrr::map_dfr(combn(levels_factor,2,simplify=FALSE),function(pair) {
    L <- L_lijst[[pair[1]]] - L_lijst[[pair[2]]]
    est <- sum(L*beta); se <- sqrt(as.numeric(t(L)%*%V%*%L))
    tibble(vergelijking=paste(pair[1],"−",pair[2]),niveau_1=pair[1],niveau_2=pair[2],
           n_1=n_distinct(mf$patient_id[mf[[factornaam]]==pair[1]]),
           n_2=n_distinct(mf$patient_id[mf[[factornaam]]==pair[2]]),
           verschil_helling=est,SE=se,conf.low=est-qnorm(.975)*se,
           conf.high=est+qnorm(.975)*se,p.value=2*pnorm(-abs(est/se)),
           methode="Wald-benadering")
  }) else tibble()
  list(hellingen=hellingen,paren=paren)
}
groephelling_resultaten <- list()
groephelling_paar_resultaten <- list()
for (outcome in uitkomsten) {
  for (factornaam in c("mstype_bl", "therapyline_bl")) {
    data_model <- ms_data_compleet %>%
      filter(!is.na(.data[[outcome]]), !is.na(.data[[factornaam]]))
    
    covar_zonder_factor <- setdiff(
      c("leeftijd_onset_bl_c", "leeftijd_bl_c", "mstype_bl", "therapyline_bl", "gender_bl"),
      factornaam
    )
    rhs <- paste(covar_zonder_factor, collapse = " + ")
    f <- as.formula(paste0(
      outcome, " ~ tijd_jaren_bl * ", factornaam, " + ", rhs,
      " + (1 + tijd_jaren_bl | patient_id)"
    ))
    fs <- as.formula(paste0(
      outcome, " ~ tijd_jaren_bl * ", factornaam, " + ", rhs,
      " + (1 | patient_id)"
    ))
    m <- draai_lmm(data_model, f, fs)
    if (is.null(m$model)) next
    
    slope_resultaat <- schat_groepshellingen(m$model, factornaam)
    slopes <- slope_resultaat$hellingen
    if (nrow(slopes)) groephelling_resultaten[[paste(outcome,factornaam)]] <-
      slopes %>% mutate(uitkomst=outcome, factor=factornaam,
                        model_type=m$model_type, .before=1)
    if (nrow(slope_resultaat$paren)) groephelling_paar_resultaten[[paste(outcome,factornaam)]] <-
      slope_resultaat$paren %>% mutate(uitkomst=outcome,factor=factornaam,.before=1)
    
  }
}

# Absolute groepshellingen (PP, RR, SP en elk DMT-niveau afzonderlijk) en
# rechtstreekse paarvergelijkingen tussen alle groepen.
groephelling_tabel <- bind_rows(groephelling_resultaten)
groephelling_paar_tabel <- bind_rows(groephelling_paar_resultaten)
if (!nrow(groephelling_paar_tabel)) groephelling_paar_tabel <- tibble(
  uitkomst=character(),factor=character(),vergelijking=character(),niveau_1=character(),
  niveau_2=character(),n_1=integer(),n_2=integer(),verschil_helling=double(),SE=double(),
  conf.low=double(),conf.high=double(),p.value=double(),methode=character(),p_adjusted_BH=double())
if (nrow(groephelling_tabel)>0) {
  groephelling_tabel <- groephelling_tabel %>%
    group_by(uitkomst,factor) %>% mutate(p_adjusted_BH=p.adjust(p.value, method="BH")) %>% ungroup()
  if (nrow(groephelling_paar_tabel)) groephelling_paar_tabel <- groephelling_paar_tabel %>%
      group_by(uitkomst,factor) %>% mutate(p_adjusted_BH=p.adjust(p.value,method="BH")) %>% ungroup()
  write_xlsx(list("Groepshellingen"=groephelling_tabel,
                  "Paarvergelijkingen"=groephelling_paar_tabel), "LMM_groepshellingen_mstype_DMT.xlsx")
  for (factornaam in c("mstype_bl","therapyline_bl")) {
    plotdata <- groephelling_tabel %>% filter(factor==factornaam) %>%
      mutate(uitkomst_label=unname(label_uitkomst[uitkomst]),
             niveau=if (factornaam=="mstype_bl") paste0("MS-type ",niveau) else paste0("DMT ",niveau))
    if (factornaam == "mstype_bl") plotdata$niveau <- factor(
      plotdata$niveau, levels=c("MS-type PP","MS-type SP","MS-type RR"))
    if (!nrow(plotdata)) next
    p_slopes <- ggplot(plotdata, aes(x=helling,y=niveau,color=niveau)) +
      geom_vline(xintercept=0,linetype="dashed",color="grey40") +
      geom_point(size=2) + geom_errorbar(aes(xmin=conf.low,xmax=conf.high),width=.18) +
      facet_wrap(~uitkomst_label,scales="free_x") +
      scale_x_continuous(breaks=scales::breaks_pretty(n=5)) +
      labs(title=paste("Geschatte jaarlijkse uitkomstverandering per",if (factornaam=="mstype_bl") "MS-type" else "behandellijn"),
           x="Verandering per jaar (95% BI)",y=NULL,color=NULL) +
      theme_minimal(base_size=11) + theme(legend.position="none")
    ggsave(paste0("forestplot_groepshellingen_",if (factornaam=="mstype_bl") "mstype_bl" else "dmt",".png"),
           p_slopes,width=11,height=7,dpi=300)
    pair_data <- groephelling_paar_tabel %>% filter(factor==factornaam) %>%
      mutate(uitkomst_label=unname(label_uitkomst[uitkomst]),
             contrast_label=paste(niveau_1,"vs",niveau_2))
    if (nrow(pair_data)) {
      p_pair <- ggplot(pair_data,aes(x=verschil_helling,y=reorder(contrast_label,verschil_helling))) +
        geom_vline(xintercept=0,linetype="dashed",color="grey40") + geom_point() +
        geom_errorbar(aes(xmin=conf.low,xmax=conf.high),width=.18) +
        facet_wrap(~uitkomst_label,scales="free_x") +
        scale_x_continuous(breaks=scales::breaks_pretty(n=5)) +
        labs(title=paste("Verschil in jaarlijkse uitkomstverandering tussen",if (factornaam=="mstype_bl") "MS-types" else "behandellijnen"),
             x="Verschil in helling (95% BI)",y=NULL) + theme_minimal(base_size=10)
      ggsave(paste0("forestplot_paarvergelijkingen_groepshellingen_",if (factornaam=="mstype_bl") "mstype_bl" else "dmt",".png"),
             p_pair,width=11,height=7,dpi=300)
    }
    for (outcome in uitkomsten) {
      traj_data <- ms_data_compleet %>%
        filter(!is.na(.data[[outcome]]),!is.na(.data[[factornaam]]),!is.na(tijd_jaren_bl)) %>%
        group_by(TimePoint,.data[[factornaam]]) %>%
        summarise(tijd=mean(tijd_jaren_bl),gemiddelde=mean(.data[[outcome]],na.rm=TRUE),
                  se=sd(.data[[outcome]],na.rm=TRUE)/sqrt(sum(!is.na(.data[[outcome]]))),
                  n=sum(!is.na(.data[[outcome]])),.groups="drop")
      names(traj_data)[names(traj_data)==factornaam] <- "niveau"
      p_traj_factor <- ggplot(traj_data,aes(x=tijd,y=gemiddelde,color=niveau,group=niveau)) +
        geom_line(linewidth=1) + geom_point(size=2) +
        geom_errorbar(aes(ymin=gemiddelde-1.96*se,ymax=gemiddelde+1.96*se),width=.15,alpha=.7) +
        labs(title=paste("Gemiddeld geobserveerd uitkomstverloop van",unname(label_uitkomst[outcome]),"per",if (factornaam=="mstype_bl") "MS-type" else "behandellijn"),
             x="Tijd sinds baseline (jaren)",
             y=unname(label_uitkomst[outcome]),color=if (factornaam=="mstype_bl") "MS-type" else "DMT-type") +
        theme_minimal(base_size=11)
      if (outcome %in% c("HPT9","T25FWT"))
        p_traj_factor <- p_traj_factor + scale_y_continuous(trans=scales::pseudo_log_trans(base=10),
                                                            breaks=c(0,5,10,20,30,40,50,60,70,80,90,100,150,200,300))
      ggsave(paste0("trajecten_",if (factornaam=="mstype_bl") "mstype_bl" else "dmt","_",outcome,".png"),
             p_traj_factor,width=8,height=5.5,dpi=300)
    }
  }
}

#---------------------------------------------------------------------
# 11. Specifieke LMM zonder FU2 ####
#
# De specifieke primaire modellen worden opnieuw geschat met alleen BL en FU1.
# Hierdoor wordt onderzocht of een eventueel verband vooral door FU2 wordt
# bepaald. De predictor blijft de baselinewaarde.

fu2_uitgesloten_resultaten <- list()
for (outcome in uitkomsten) {
  for (predictor in predictoren) {
    data_model <- filter_hoofd(ms_data_compleet, predictor, outcome) %>%
      filter(TimePoint %in% c(1, 2))
    if (n_distinct(data_model$patient_id) < 20) next
    
    f <- as.formula(paste0(
      outcome, " ~ tijd_jaren_bl * ", predictor, " + ", covariaten,
      " + (1 + tijd_jaren_bl | patient_id)"
    ))
    fs <- as.formula(paste0(
      outcome, " ~ tijd_jaren_bl * ", predictor, " + ", covariaten,
      " + (1 | patient_id)"
    ))
    m <- draai_lmm(data_model, f, fs)
    if (is.null(m$model)) next
    co <- tidy(m$model, effects = "fixed", conf.int = TRUE) %>%
      filter(term == paste0("tijd_jaren_bl:", predictor))
    if (nrow(co) == 1) {
      fu2_uitgesloten_resultaten[[paste(outcome, predictor)]] <- co %>%
        transmute(uitkomst = outcome, predictor = predictor,
                  estimate, conf.low, conf.high, p.value,
                  n_patienten = n_model_patienten(m$model),
                  n_observaties = n_model_observaties(m$model),
                  model_type = m$model_type)
    }
  }
}

fu2_uitgesloten_tabel <- bind_rows(fu2_uitgesloten_resultaten)
if (nrow(fu2_uitgesloten_tabel) > 0) {
  fu2_uitgesloten_tabel <- fu2_uitgesloten_tabel %>%
    mutate(p_adjusted = p.adjust(p.value, method = "BH"))
  print(fu2_uitgesloten_tabel)
  write_xlsx(fu2_uitgesloten_tabel, "aanvullend_LMM_zonder_FU2.xlsx")
}

#---------------------------------------------------------------------
# 12. Specifieke LMM met ruwe predictoren ####
#
# Dezelfde specifieke LMM's als in Deel 2, maar nu met de ruwe baselinewaarden
# in plaats van de HC-z-scores die daarna binnen de MS-groep zijn gestandaardiseerd.
# Dit vergelijkt ruwe met HC-z-geschaalde waarden; zowel schaal als normatieve
# correctie verschillen. Het is dus geen zuivere controle van alleen de eenheid.
# Ontbrekende waarden kunnen bovendien de beschikbare cases beïnvloeden.

raw_predictor_map <- c(
  NFL_std = "NFL", GFAP_std = "GFAP", nMUCCA_std = "nMUCCA",
  nLesionVol_std = "nLesionVol", nTBV_std = "nTBV", nDGMV_std = "nDGMV",
  Cortex_thickness_std = "Cortex_thickness", Brain_PAD_std = "Brain_PAD"
)

raw_lmm_resultaten <- list()
for (predictor_std in predictoren) {
  predictor_raw <- raw_predictor_map[[predictor_std]]
  for (outcome in uitkomsten) {
    data_model <- filter_hoofd(ms_data_compleet, predictor_std, outcome) %>%
      filter(!is.na(.data[[predictor_raw]]))
    if (n_distinct(data_model$patient_id) < 20) next
    
    f <- as.formula(paste0(
      outcome, " ~ tijd_jaren_bl * ", predictor_raw, " + ", covariaten,
      " + (1 + tijd_jaren_bl | patient_id)"
    ))
    fs <- as.formula(paste0(
      outcome, " ~ tijd_jaren_bl * ", predictor_raw, " + ", covariaten,
      " + (1 | patient_id)"
    ))
    m <- draai_lmm(data_model, f, fs)
    if (is.null(m$model)) next
    co <- tidy(m$model, effects = "fixed", conf.int = TRUE) %>%
      filter(term == paste0("tijd_jaren_bl:", predictor_raw))
    if (nrow(co) == 1) {
      raw_lmm_resultaten[[paste(outcome, predictor_raw)]] <- co %>%
        transmute(uitkomst = outcome, predictor = predictor_raw,
                  estimate, conf.low, conf.high, p.value,
                  n_patienten = n_model_patienten(m$model),
                  n_observaties = n_model_observaties(m$model),
                  model_type = m$model_type)
    }
  }
}

raw_lmm_tabel <- bind_rows(raw_lmm_resultaten)
if (nrow(raw_lmm_tabel) > 0) {
  raw_lmm_tabel <- raw_lmm_tabel %>%
    mutate(p_adjusted = p.adjust(p.value, method = "BH"))
  print(raw_lmm_tabel)
  write_xlsx(raw_lmm_tabel, "aanvullend_LMM_ruwe_predictoren.xlsx")
}

#---------------------------------------------------------------------
# 13. Baselinepredictoren per EDSS-progressiegroep ####
edss_progressie_replicatie <- progressie_bl_fu2 %>%
  transmute(patient_id, progressie = progressie_edss) %>%
  filter(!is.na(progressie))

replicatie_data <- ms_data_compleet %>%
  filter(TimePoint == 1) %>%
  select(patient_id, age, leeftijd_bl_c, leeftijd_onset_bl_c, mstype_bl,
         therapyline_bl, gender_bl, all_of(predictoren)) %>%
  left_join(fu2_tijden, by="patient_id") %>%
  inner_join(edss_progressie_replicatie, by = "patient_id") %>%
  filter(!is.na(progressie))

# Complete cases houden de baselinevergelijking gelijk tussen predictoren.
replicatie_variabelen <- c("progressie", predictoren, "tijd_fu2_jaren", "leeftijd_bl_c",
                           "leeftijd_onset_bl_c", "mstype_bl", "therapyline_bl", "gender_bl")
replicatie_data <- replicatie_data %>%
  filter(if_all(all_of(replicatie_variabelen), ~ !is.na(.)))
# Beschrijvende vergelijking van biomarkerwaarden tussen progressie/no progressie,
# analoog aan de in het onderzoek beschreven groepsvergelijking. Dit gebeurt op
# baseline en uitsluitend voor de beschikbare baselinewaarden.
replicatie_groepsvergelijking <- list()
for (predictor in predictoren) {
  d <- replicatie_data %>% filter(!is.na(.data[[predictor]]))
  if (n_distinct(d$progressie) < 2) next
  
  m <- tryCatch(
    lm(as.formula(paste0(predictor, " ~ progressie")), data = d),
    error = function(e) NULL
  )
  if (is.null(m)) next
  
  co <- tidy(m, conf.int = TRUE) %>% filter(term == "progressieTRUE")
  if (nrow(co) == 1) {
    replicatie_groepsvergelijking[[predictor]] <- co %>%
      mutate(predictor = predictor, n_patienten = nrow(d))
  }
}

replicatie_groep_tabel <- bind_rows(replicatie_groepsvergelijking)
if (nrow(replicatie_groep_tabel) > 0) {
  replicatie_groep_tabel <- replicatie_groep_tabel %>%
    mutate(p_adjusted = p.adjust(p.value, method = "BH"))
  print(replicatie_groep_tabel)
  write_xlsx(replicatie_groep_tabel,
             "replicatie_EDSS_progressie_baseline_groepen.xlsx")
}

#---------------------------------------------------------------------
# 14. Versterkte inclusie: uitkomstmaat verplicht op ALLE 3 tijdstippen ####
#
# Strenger dan filter_hoofd() (die alleen BL+FU1 eist): hier moet de
# uitkomstmaat aanwezig zijn op BL, FU1 EN FU2. Kleinste, maar meest
# "complete" subgroep -- check of resultaten overeind blijven bij mensen
# met de langste, meest volledige follow-up.

filter_alle_tijdstippen <- function(data, predictor, outcome) {
  patienten_compleet <- data %>%
    filter(!is.na(.data[[outcome]])) %>%
    group_by(patient_id) %>%
    summarise(n_tijdstippen = n_distinct(TimePoint), .groups = "drop") %>%
    filter(n_tijdstippen == 3) %>%
    pull(patient_id)
  
  patienten_predictor <- data %>%
    filter(TimePoint == 1, !is.na(.data[[predictor]])) %>%
    pull(patient_id)
  
  geschikt <- intersect(patienten_compleet, patienten_predictor)
  data %>% filter(patient_id %in% geschikt, !is.na(.data[[outcome]]))
}

versterkt_resultaten <- list()
for (outcome in uitkomsten) {
  for (predictor in predictoren) {
    data_model <- filter_alle_tijdstippen(ms_data_compleet, predictor, outcome)
    if (n_distinct(data_model$patient_id) < 20) next
    
    f <- as.formula(paste0(outcome, " ~ tijd_jaren_bl * ", predictor, " + ", covariaten,
                           " + (1 + tijd_jaren_bl | patient_id)"))
    fs <- as.formula(paste0(outcome, " ~ tijd_jaren_bl * ", predictor, " + ", covariaten,
                            " + (1 | patient_id)"))
    m <- draai_lmm(data_model, f, fs)
    if (is.null(m$model)) next
    
    co <- tidy(m$model, effects = "fixed", conf.int = TRUE) %>%
      filter(term == paste0("tijd_jaren_bl:", predictor))
    if (nrow(co) == 1) {
      versterkt_resultaten[[paste(outcome, predictor)]] <- co %>%
        transmute(uitkomst = outcome, predictor = predictor,
                  estimate, conf.low, conf.high, p.value,
                  n_patienten = n_model_patienten(m$model),
                  n_observaties = n_model_observaties(m$model),
                  model_type = m$model_type)
    }
  }
}
versterkt_tabel <- bind_rows(versterkt_resultaten)
if (nrow(versterkt_tabel) > 0) {
  versterkt_tabel <- versterkt_tabel %>% mutate(p_adjusted = p.adjust(p.value, method = "BH"))
  print(versterkt_tabel)
  write_xlsx(versterkt_tabel, "aanvullend_versterkte_inclusie_alle3.xlsx")
}

#---------------------------------------------------------------------
# 15. Verzwakte inclusie: uitkomstmaat alleen verplicht op baseline ####
#
# Voor ALLE 24 combinaties (niet alleen eerder significante), i.t.t. de
# sensitiviteitsanalyse in Deel 2 die dit alleen deed voor significante
# hoofdresultaten. Grootste, meest inclusieve steekproef per model.

filter_alleen_baseline <- function(data, predictor, outcome) {
  geschikte_patienten <- data %>%
    filter(TimePoint == 1, !is.na(.data[[predictor]]), !is.na(.data[[outcome]])) %>%
    pull(patient_id)
  data %>% filter(patient_id %in% geschikte_patienten, !is.na(.data[[outcome]]))
}

verzwakt_resultaten <- list()
for (outcome in uitkomsten) {
  for (predictor in predictoren) {
    data_model <- filter_alleen_baseline(ms_data_compleet, predictor, outcome)
    if (n_distinct(data_model$patient_id) < 20) next
    
    f <- as.formula(paste0(outcome, " ~ tijd_jaren_bl * ", predictor, " + ", covariaten,
                           " + (1 + tijd_jaren_bl | patient_id)"))
    fs <- as.formula(paste0(outcome, " ~ tijd_jaren_bl * ", predictor, " + ", covariaten,
                            " + (1 | patient_id)"))
    m <- draai_lmm(data_model, f, fs)
    if (is.null(m$model)) next
    
    co <- tidy(m$model, effects = "fixed", conf.int = TRUE) %>%
      filter(term == paste0("tijd_jaren_bl:", predictor))
    if (nrow(co) == 1) {
      verzwakt_resultaten[[paste(outcome, predictor)]] <- co %>%
        transmute(uitkomst = outcome, predictor = predictor,
                  estimate, conf.low, conf.high, p.value,
                  n_patienten = n_model_patienten(m$model),
                  n_observaties = n_model_observaties(m$model),
                  model_type = m$model_type)
    }
  }
}
verzwakt_tabel <- bind_rows(verzwakt_resultaten)
if (nrow(verzwakt_tabel) > 0) {
  verzwakt_tabel <- verzwakt_tabel %>% mutate(p_adjusted = p.adjust(p.value, method = "BH"))
  print(verzwakt_tabel)
  write_xlsx(verzwakt_tabel, "aanvullend_verzwakte_inclusie_alleen_baseline.xlsx")
}

#---------------------------------------------------------------------
# 16. Spaghetti-plots: individuele trajecten per uitkomstmaat ####
#
# Voor elke uitkomstmaat: 1 lijn per patient (grijs, dun) over tijd, met
# daaroverheen een dikke, gekleurde samenvattende lijn (gemiddelde OF
# mediaan -- instelbaar via het argument "samenvatting_type").


maak_spaghetti_plot <- function(data, outcome_col, outcome_label, samenvatting_type = "mean") {
  
  data_individueel <- data %>%
    filter(!is.na(.data[[outcome_col]]), !is.na(tijd_jaren_bl))
  
  samenvatting_data <- data_individueel %>%
    group_by(TimePoint) %>%
    summarise(
      x_tijd = mean(tijd_jaren_bl, na.rm = TRUE),
      y_waarde = if (samenvatting_type == "mean") {
        mean(.data[[outcome_col]], na.rm = TRUE)
      } else {
        median(.data[[outcome_col]], na.rm = TRUE)
      },
      n = n(),
      .groups = "drop"
    ) %>%
    arrange(x_tijd)
  
  label_lijn <- if (samenvatting_type == "mean") "Gemiddelde" else "Mediaan"
  trend <- if (nrow(samenvatting_data) >= 2) stats::lm(y_waarde ~ x_tijd, data=samenvatting_data) else NULL
  lijnvergelijking <- if (!is.null(trend)) {
    b <- unname(coef(trend)); sprintf("y = %.3f × x %s %.3f", b[2], ifelse(b[1] < 0, "−", "+"), abs(b[1]))
  } else "te weinig meetmomenten voor een lijnvergelijking"
  
  p <- ggplot() +
    geom_line(data = data_individueel,
              aes(x = tijd_jaren_bl, y = .data[[outcome_col]], group = patient_id),
              color = "grey60", alpha = 0.35, linewidth = 0.3) +
    geom_line(data = samenvatting_data, aes(x = x_tijd, y = y_waarde),
              color = "#B2182B", linewidth = 1.3) +
    geom_point(data = samenvatting_data, aes(x = x_tijd, y = y_waarde),
               color = "#B2182B", size = 2.5) +
    labs(
      title = paste("Individuele trajecten van", outcome_label, "met", tolower(label_lijn), "lijn"),
      x = "Tijd sinds baseline (jaren)", y = outcome_label
    ) +
    theme_minimal(base_size = 12)
  if (outcome_col %in% c("HPT9", "T25FWT")) {
    p <- p + scale_y_continuous(trans=scales::pseudo_log_trans(base=10),
                                breaks=c(0, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 150, 200, 300))
  }
  p
}

outcome_labels_plot <- c(edss = "EDSS", HPT9 = "9-HPT (seconden)", T25FWT = "T25FWT (seconden)")

for (outcome in uitkomsten) {
  p_gem <- maak_spaghetti_plot(ms_data_compleet, outcome, outcome_labels_plot[[outcome]],
                               samenvatting_type = "mean")
  ggsave(paste0("spaghetti_", outcome, "_gemiddelde.png"), plot = p_gem,
         width = 8, height = 5.5, dpi = 300)
  
  p_med <- maak_spaghetti_plot(ms_data_compleet, outcome, outcome_labels_plot[[outcome]],
                               samenvatting_type = "median")
  ggsave(paste0("spaghetti_", outcome, "_mediaan.png"), plot = p_med,
         width = 8, height = 5.5, dpi = 300)
}


#---------------------------------------------------------------------
# 17. Predictorcombinaties met laagste AIC en LMMs op combi-subsets ####
set.seed(20261020)
# ML-estimatie is gebruikt zodat modellen met verschillende fixed effects
# op AIC/BIC vergeleken kunnen worden. Per uitkomst is de analysegroep bepaald
# met BL en FU1 van die uitkomst, alle acht baselinepredictoren en baselinecovariaten.
combinatie_aic_resultaten <- list()
combinatie_datasets <- list()
covariaten_baseline_aic <- c("leeftijd_onset_bl_c", "leeftijd_bl_c", "mstype_bl",
                             "therapyline_bl", "gender_bl")
for (outcome in uitkomsten) {
  basis_ids <- filter_hoofd(ms_data_compleet, predictoren[1], outcome) %>% pull(patient_id) %>% unique()
  d0 <- ms_data_compleet %>% filter(patient_id %in% basis_ids) %>%
    group_by(patient_id) %>%
    filter(all(if_all(all_of(c(predictoren, covariaten_baseline_aic)), ~ !is.na(.)))) %>%
    ungroup()
  combinatie_datasets[[outcome]] <- d0
  f_nul <- as.formula(paste0(outcome, " ~ tijd_jaren_bl + ", covariaten, " + (1 | patient_id)"))
  m_nul <- tryCatch(lmer(f_nul, data=d0, REML=FALSE), error=function(e) NULL)
  for (k in seq_along(predictoren)) for (subset in combn(predictoren, k, simplify = FALSE)) {
    f <- as.formula(paste0(outcome, " ~ tijd_jaren_bl * (", paste(subset, collapse = " + "), ") + ", covariaten, " + (1 | patient_id)"))
    m <- tryCatch(lmer(f, data = d0, REML = FALSE), error = function(e) NULL)
    if (is.null(m)) next
    status_model <- status_lmm(m)
    lrt <- if (!is.null(m_nul)) tryCatch(anova(m_nul, m), error=function(e) NULL) else NULL
    r2 <- tryCatch(performance::r2_nakagawa(m), error=function(e) NULL)
    lrt_chisq <- if (!is.null(lrt) && nrow(lrt)>=2 && "Chisq" %in% names(lrt)) as.numeric(lrt$Chisq[2]) else NA_real_
    lrt_df_kolom <- if (!is.null(lrt)) intersect(c("Df", "Chi Df"), names(lrt)) else character()
    lrt_df <- if (!is.null(lrt) && nrow(lrt)>=2 && length(lrt_df_kolom))
      as.numeric(lrt[[lrt_df_kolom[1]]][2]) else NA_real_
    lrt_p <- if (!is.null(lrt) && nrow(lrt)>=2 && "Pr(>Chisq)" %in% names(lrt)) as.numeric(lrt$`Pr(>Chisq)`[2]) else NA_real_
    combinatie_aic_resultaten[[paste(outcome, paste(subset, collapse = "+"), sep = "_")]] <- tibble(
      uitkomst = outcome, predictoren = paste(subset, collapse = " + "), n_predictoren = length(subset),
      n_patienten = n_model_patienten(m), n_observaties=n_model_observaties(m), AIC = AIC(m), BIC = BIC(m),
      model_type="AIC-kandidaat (alleen random intercept)",
      random_effects_structuur="Alleen random intercept",
      convergent=status_model$convergent,singulier=status_model$singulier,
      convergentie_melding=status_model$convergentie_melding,
      R2_marginaal=if (is.null(r2)) NA_real_ else as.numeric(r2$R2_marginal),
      R2_conditioneel=if (is.null(r2)) NA_real_ else as.numeric(r2$R2_conditional),
      LRT_chi_kwadraat=lrt_chisq, LRT_df=lrt_df, LRT_p=lrt_p)
  }
}
combinatie_aic_tabel <- bind_rows(combinatie_aic_resultaten) %>% group_by(uitkomst) %>%
  mutate(delta_AIC = AIC - min(AIC, na.rm = TRUE), beste_AIC = AIC == min(AIC, na.rm = TRUE), LRT_p_adjusted_BH=p.adjust(LRT_p,method="BH")) %>% ungroup()
beste_combinaties <- combinatie_aic_tabel %>% filter(beste_AIC)
label_predictorcombinatie <- function(x) vapply(strsplit(x, " + ", fixed=TRUE), function(vars) {
  labs <- unname(label_predictor[trimws(vars)])
  labs[is.na(labs)] <- trimws(vars[is.na(labs)])
  paste(labs, collapse=" + ")
}, character(1))
combinatie_aic_tabel <- combinatie_aic_tabel %>%
  mutate(predictoren_label=label_predictorcombinatie(predictoren))
beste_combinaties <- combinatie_aic_tabel %>% filter(beste_AIC)

# Neem minimaal de top 10 per uitkomst mee, en breid die zo nodig uit zodat
# alle modellen met ΔAIC <= 2 worden meegenomen.
selecteer_aic_kandidaten <- function(data) {
  data %>% group_by(uitkomst) %>%
    arrange(delta_AIC,AIC,n_predictoren,.by_group=TRUE) %>%
    mutate(aic_rang=row_number()) %>%
    filter(aic_rang <= 10 | delta_AIC <= 2) %>%
    select(-aic_rang) %>% ungroup()
}
# Patiëntgebonden 5-fold cross-validatie voor deze AIC-kandidaten per
# uitkomst. Een patiënt kan nooit tegelijk in train- en testset zitten.
cv_kandidaten <- selecteer_aic_kandidaten(combinatie_aic_tabel)
cv_kand_sleutels <- paste(cv_kandidaten$uitkomst, cv_kandidaten$predictoren, sep="||")
cv_voorspellingen <- list()
cv_fold_maps <- lapply(combinatie_datasets, function(d) {
  ids <- unique(d$patient_id); k <- min(5,length(ids))
  tibble(patient_id=sample(ids),cv_fold=rep(seq_len(k),length.out=length(ids)))
})
for (i in seq_len(nrow(combinatie_aic_tabel))) {
  rij <- combinatie_aic_tabel[i,]
  if (!(paste(rij$uitkomst, rij$predictoren, sep="||") %in% cv_kand_sleutels)) next
  outcome <- rij$uitkomst
  subset <- trimws(strsplit(rij$predictoren, " + ", fixed=TRUE)[[1]])
  d0 <- combinatie_datasets[[outcome]]
  f_cv <- as.formula(paste0(outcome, " ~ tijd_jaren_bl * (", paste(subset, collapse=" + "), ") + ", covariaten, " + (1 | patient_id)"))
  fold_map <- cv_fold_maps[[outcome]]
  folds <- max(fold_map$cv_fold)
  d0 <- d0 %>% left_join(fold_map, by="patient_id")
  for (fold in seq_len(folds)) {
    train <- filter(d0, cv_fold != fold); test <- filter(d0, cv_fold == fold)
    m_cv <- tryCatch(lmer(f_cv, data=train, REML=FALSE), error=function(e) NULL)
    if (is.null(m_cv)) next
    valid <- complete.cases(test[, all.vars(f_cv), drop=FALSE])
    test <- test[valid, , drop=FALSE]
    if (!nrow(test)) next
    pred <- tryCatch(as.numeric(predict(m_cv, newdata=test, re.form=NA, allow.new.levels=TRUE)),
                     error=function(e) rep(NA_real_, nrow(test)))
    cv_voorspellingen[[paste(i,fold)]] <- tibble(uitkomst=outcome, predictoren=rij$predictoren,
                                                 patient_id=test$patient_id,cv_fold=fold, geobserveerd=test[[outcome]], voorspeld=pred)
  }
}
# Referentiemodel zonder biomarkerpredictoren gebruikt exact dezelfde folds.
for (outcome in names(combinatie_datasets)) {
  d0 <- combinatie_datasets[[outcome]]; fold_map <- cv_fold_maps[[outcome]]
  d0 <- d0 %>% left_join(fold_map, by="patient_id")
  f0 <- as.formula(paste0(outcome," ~ tijd_jaren_bl + ",covariaten," + (1 | patient_id)"))
  for (fold in sort(unique(d0$cv_fold))) {
    train <- filter(d0,cv_fold!=fold); test <- filter(d0,cv_fold==fold)
    m0 <- tryCatch(lmer(f0,data=train,REML=FALSE),error=function(e) NULL)
    if (is.null(m0)) next
    valid <- complete.cases(test[,all.vars(f0),drop=FALSE]); test <- test[valid,,drop=FALSE]
    if (!nrow(test)) next
    pred <- tryCatch(as.numeric(predict(m0,newdata=test,re.form=NA,allow.new.levels=TRUE)),
                     error=function(e) rep(NA_real_,nrow(test)))
    cv_voorspellingen[[paste("nul",outcome,fold)]] <- tibble(uitkomst=outcome,
                                                             predictoren="(geen predictor)",patient_id=test$patient_id,cv_fold=fold,
                                                             geobserveerd=test[[outcome]],voorspeld=pred)
  }
}
cv_voorspellingen_tabel <- bind_rows(cv_voorspellingen)
cv_model_tabel <- if (nrow(cv_voorspellingen_tabel)) cv_voorspellingen_tabel %>%
  filter(is.finite(geobserveerd), is.finite(voorspeld)) %>%
  group_by(uitkomst, predictoren) %>% summarise(
    CV_RMSE=sqrt(mean((geobserveerd-voorspeld)^2)),
    CV_MAE=mean(abs(geobserveerd-voorspeld)),
    CV_R2=if (sum((geobserveerd-mean(geobserveerd))^2)>0)
      1-sum((geobserveerd-voorspeld)^2)/sum((geobserveerd-mean(geobserveerd))^2) else NA_real_,
    n_patienten=n_distinct(patient_id),n_observaties=n(),
    n_CV_folds=n_distinct(cv_fold), n_voorspellingen=n(), .groups="drop") else tibble(uitkomst=character(),predictoren=character(),CV_RMSE=double(),CV_MAE=double(),CV_R2=double(),n_patienten=integer(),n_observaties=integer(),n_CV_folds=integer(),n_voorspellingen=integer())
cv_model_tabel <- cv_model_tabel %>%
  group_by(uitkomst) %>%
  mutate(CV_RMSE_nul=CV_RMSE[predictoren=="(geen predictor)"][1],
         CV_MAE_nul=CV_MAE[predictoren=="(geen predictor)"][1],
         CV_R2_nul=CV_R2[predictoren=="(geen predictor)"][1],
         verschil_CV_RMSE_vs_nul=CV_RMSE-CV_RMSE_nul,
         verschil_CV_MAE_vs_nul=CV_MAE-CV_MAE_nul) %>% ungroup()
combinatie_aic_tabel <- combinatie_aic_tabel %>%
  left_join(cv_model_tabel %>%
              rename(n_patienten_CV=n_patienten, n_observaties_CV=n_observaties),
            by=c("uitkomst","predictoren")) %>%
  mutate(CV_methode="Exploratieve 5-fold patiëntgebonden CV voor minimaal de top 10 plus alle modellen met ΔAIC <= 2 per uitkomst; populatiegemiddelde voorspelling; nested CV nodig voor onbevooroordeelde modelselectie")
aic_kandidaten_per_uitkomst <- selecteer_aic_kandidaten(combinatie_aic_tabel) %>%
  mutate(CV_status=if_else(is.finite(CV_RMSE),"5-fold CV berekend",
                           "Geen geldige CV-voorspellingen beschikbaar"))
top10_delta_per_predictor <- combinatie_aic_tabel %>%
  select(uitkomst,predictoren_model=predictoren,predictoren_label,delta_AIC,AIC,BIC,
         n_predictoren,n_patienten,n_observaties,R2_marginaal,R2_conditioneel,
         LRT_chi_kwadraat,LRT_df,LRT_p,LRT_p_adjusted_BH) %>%
  tidyr::separate_rows(predictoren_model,sep="\\s*\\+\\s*") %>%
  rename(predictor=predictoren_model) %>%
  mutate(predictor_label=unname(label_predictor[predictor])) %>%
  group_by(uitkomst,predictor,predictor_label) %>%
  arrange(delta_AIC,AIC,n_predictoren,.by_group=TRUE) %>%
  slice_head(n=10) %>% ungroup()
write_xlsx(list("Volledige vergelijking"=combinatie_aic_tabel,
                "CV ook nulmodel"=cv_model_tabel,
                "Top10 + alle ΔAIC ≤2"=aic_kandidaten_per_uitkomst,
                "Top 10 per predictor"=top10_delta_per_predictor),
           "aanvullend_predictorcombinaties_AIC.xlsx")
if (nrow(cv_model_tabel)>0) {
  cv_plotdata <- cv_model_tabel %>%
    left_join(combinatie_aic_tabel %>% select(uitkomst,predictoren,delta_AIC),
              by=c("uitkomst","predictoren")) %>%
    mutate(model_label=if_else(predictoren=="(geen predictor)","Zonder biomarkerpredictor",
                               label_predictorcombinatie(predictoren)),
           uitkomst_label=factor(unname(label_uitkomst[as.character(uitkomst)]),levels=uitkomst_labels_plotvolgorde),
           cv_status=case_when(predictoren=="(geen predictor)" ~ "Nulmodel",
                               CV_RMSE < CV_RMSE_nul ~ "Lagere RMSE dan nulmodel",
                               TRUE ~ "Hogere of gelijke RMSE"),
           model_key=paste(uitkomst,model_label,sep="::"))
  cv_levels <- cv_plotdata %>% arrange(uitkomst_label,desc(is.na(delta_AIC)),desc(delta_AIC)) %>% pull(model_key)
  cv_plotdata$model_key <- factor(cv_plotdata$model_key,levels=unique(cv_levels))
  p_cv_rmse <- ggplot(cv_plotdata,aes(x=CV_RMSE,y=model_key,fill=cv_status)) +
    geom_col(show.legend=FALSE) + facet_wrap(~uitkomst_label,scales="free_y") +
    scale_fill_manual(values=c("Lagere RMSE dan nulmodel"="#2166AC",
                               "Hogere of gelijke RMSE"="#B2182B","Nulmodel"="grey60"),guide="none") +
    scale_y_discrete(labels=setNames(cv_plotdata$model_label,cv_plotdata$model_key)) +
    labs(title="Cross-validatie: RMSE van baselinecombinaties, gerangschikt op ΔAIC",
         x="RMSE in test-folds (lager is beter)",y=NULL) + theme_minimal(base_size=10)
  ggsave("crossvalidatie_RMSE_AIC_kandidaten.png",p_cv_rmse,width=12,height=8,dpi=300)
}
# QQ-diagnostiek voor de best passende predictorcombinatie per uitkomst.
for (i in seq_len(nrow(beste_combinaties))) {
  outcome <- beste_combinaties$uitkomst[i]
  subset <- trimws(strsplit(beste_combinaties$predictoren[i], "+", fixed = TRUE)[[1]])
  ids_best <- filter_hoofd(ms_data_compleet, subset[1], outcome) %>% pull(patient_id) %>% unique()
  d_best <- ms_data_compleet %>% filter(patient_id %in% ids_best) %>%
    group_by(patient_id) %>% filter(all(if_all(all_of(predictoren), ~ !is.na(.)))) %>% ungroup()
  f_best <- as.formula(paste0(outcome, " ~ tijd_jaren_bl * (", paste(subset, collapse = " + "), ") + ", covariaten, " + (1 | patient_id)"))
  m_best <- tryCatch(lmer(f_best, data = d_best, REML = FALSE), error = function(e) NULL)
  if (!is.null(m_best)) maak_residu_qq(m_best, paste("Beste-AIC-combinatie:", outcome))
}
beste_combinaties_plot <- beste_combinaties %>% mutate(uitkomst_label=factor(unname(label_uitkomst[as.character(uitkomst)]),levels=uitkomst_labels_plotvolgorde))
p_best <- ggplot(beste_combinaties_plot, aes(x = uitkomst_label, y = AIC, label = predictoren_label)) +
  geom_col(fill = "#2166AC") + geom_text(aes(y = AIC, label = predictoren_label), hjust = -0.05, size = 3) +
  coord_flip() + labs(title = "Predictorcombinatie met laagste AIC per uitkomstmaat", x = NULL, y = "AIC") + theme_minimal()
ggsave("laagste_AIC_predictorcombinatie.png", p_best, width = 11, height = 5, dpi = 300)

# Per uitkomst worden minimaal de tien laagste ΔAIC-modellen getoond, plus alle
# modellen met ΔAIC <= 2; kleur geeft de gebruikelijke ondersteuningsband aan.
for (outcome in uitkomsten) {
  delta_plotdata <- aic_kandidaten_per_uitkomst %>%
    filter(uitkomst == outcome) %>%
    mutate(delta_aic_band=factor(case_when(delta_AIC < 2 ~ "< 2",
                                           delta_AIC < 7 ~ "2–<7",
                                           TRUE ~ "≥ 7"),
                                 levels=c("< 2","2–<7","≥ 7")),
           predictoren_plot = reorder(predictoren_label, -delta_AIC))
  if (nrow(delta_plotdata) == 0) next
  p_delta <- ggplot(delta_plotdata, aes(x=delta_AIC, y=predictoren_plot, fill=delta_aic_band)) +
    geom_col(orientation="y") +
    scale_fill_manual(values=c("< 2"="#2166AC","2–<7"="#75AADB","≥ 7"="#BDBDBD"),
                      name="ΔAIC-band") +
    scale_x_continuous(limits=c(0, NA), breaks=scales::breaks_pretty(n=5), expand=expansion(mult=c(0, .05))) +
    labs(title=paste("Predictorcombinaties gerangschikt op ΔAIC:", label_uitkomst[[outcome]]),
         x="ΔAIC t.o.v. beste combinatie", y=NULL) +
    theme_minimal(base_size=10)
  hoogte <- max(5, min(16, 0.24*nrow(delta_plotdata)))
  ggsave(paste0("delta_AIC_combinaties_", outcome, ".png"), p_delta,
         width=12, height=hoogte, dpi=300)
}

# Interactie-effecten (predictor × tijd) voor alle modellen met ΔAIC = 0.
# De modelrij bevat steeds de predictoren van het geselecteerde model.
beste_interactie_resultaten <- list()
for (i in seq_len(nrow(beste_combinaties))) {
  rij <- beste_combinaties[i,]
  outcome <- rij$uitkomst
  subset <- trimws(strsplit(rij$predictoren, " + ", fixed=TRUE)[[1]])
  d_best <- combinatie_datasets[[outcome]]
  f_best <- as.formula(paste0(outcome, " ~ tijd_jaren_bl * (", paste(subset, collapse=" + "), ") + ", covariaten, " + (1 | patient_id)"))
  m_best <- tryCatch(lmer(f_best, data=d_best, REML=FALSE), error=function(e) NULL)
  if (is.null(m_best)) next
  co <- broom.mixed::tidy(m_best, effects="fixed", conf.int=TRUE) %>%
    filter(grepl("^tijd_jaren_bl:", term)) %>%
    mutate(predictor=sub("^tijd_jaren_bl:", "", term),
           uitkomst=outcome, predictoren_model=rij$predictoren_label,
           n_patienten=n_model_patienten(m_best), n_observaties=n_model_observaties(m_best))
  if (nrow(co)) beste_interactie_resultaten[[paste(outcome,i)]] <- co
}
beste_interactie_tabel <- bind_rows(beste_interactie_resultaten)
if (nrow(beste_interactie_tabel)) beste_interactie_tabel <- beste_interactie_tabel %>%
  mutate(p_adjusted_BH=p.adjust(p.value, method="BH"))
write_xlsx(beste_interactie_tabel, "interacties_predictor_tijd_deltaAIC_0.xlsx")
if (nrow(beste_interactie_tabel)>0) {
  beste_interactie_plotdata <- beste_interactie_tabel %>%
    mutate(predictor_label=unname(label_predictor[predictor]),
           uitkomst_label=unname(label_uitkomst[uitkomst]),
           predictor_label=if_else(is.na(predictor_label), predictor, predictor_label))
  p_beste_interactie <- ggplot(beste_interactie_plotdata,
                               aes(x=estimate, y=reorder(predictor_label, estimate))) +
    geom_vline(xintercept=0, linetype="dashed", color="grey40") +
    geom_point() + geom_errorbar(aes(xmin=conf.low,xmax=conf.high), width=.2) +
    facet_wrap(~uitkomst_label, scales="free_y") +
    scale_x_continuous(breaks=scales::breaks_pretty(n=5)) +
    labs(title="Predictor-tijd-effecten in de modellen met laagste AIC",
         x="Verandering in uitkomst per jaar per SD predictor (95% BI)", y=NULL) +
    theme_minimal(base_size=10)
  ggsave("forestplot_interacties_predictor_tijd_deltaAIC_0.png", p_beste_interactie,
         width=11, height=7, dpi=300)
}

# Sensitiviteitsanalyse: specifieke LMM's met predictor-specifieke beschikbare N.
# Dit zijn de voormalige specifieke hoofdmodellen uit Deel 2.
maxn_specifiek_resultaten <- list()
for (outcome in uitkomsten) {
  for (predictor in predictoren) {
    data_maxn <- filter_hoofd(ms_data_compleet, predictor, outcome)
    if (n_distinct(data_maxn$patient_id) < 20 || nrow(data_maxn)==0) next
    
    f_vol <- as.formula(paste0(outcome, " ~ tijd_jaren_bl * ", predictor,
                               " + ", covariaten, " + (1 + tijd_jaren_bl | patient_id)"))
    f_simpel <- as.formula(paste0(outcome, " ~ tijd_jaren_bl * ", predictor,
                                  " + ", covariaten, " + (1 | patient_id)"))
    fit_maxn <- draai_lmm(data_maxn, f_vol, f_simpel)
    if (is.null(fit_maxn$model)) next
    
    co <- broom.mixed::tidy(fit_maxn$model, effects="fixed", conf.int=TRUE) %>%
      filter(term == paste0("tijd_jaren_bl:", predictor))
    if (nrow(co) != 1) next
    maxn_specifiek_resultaten[[paste(outcome,predictor)]] <- co %>%
      transmute(uitkomst=outcome, predictor=predictor, estimate, conf.low, conf.high,
                p.value, n_patienten=n_model_patienten(fit_maxn$model),
                n_observaties=n_model_observaties(fit_maxn$model),
                model_type=fit_maxn$model_type,
                subset="Predictor-specifiek; BL- en FU1-uitkomst beschikbaar")
  }
}
maxn_specifiek_tabel <- bind_rows(maxn_specifiek_resultaten)
maxn_vergelijking <- tibble()
bestand_primaire_resultaten <- "resultaten_alle_modellen.rds"
if (file.exists(bestand_primaire_resultaten) && nrow(maxn_specifiek_tabel)>0) {
  primair <- readRDS(bestand_primaire_resultaten) %>%
    filter(!gefaald, is.finite(estimate)) %>%
    transmute(uitkomst=as.character(uitkomst), predictor=as.character(predictor),
              estimate, conf.low, conf.high, p.value,
              n_patienten=as.integer(n_patienten),
              variant="Hoofdanalyse: gelijke subset")
  maxn_vergelijking <- bind_rows(
    primair,
    maxn_specifiek_tabel %>%
      mutate(uitkomst=as.character(uitkomst), predictor=as.character(predictor),
             variant="Sensitiviteit: maximale N")
  ) %>%
    mutate(predictor_label=unname(label_predictor[predictor]),
           uitkomst_label=unname(label_uitkomst[uitkomst]))
}
write_xlsx(list("Maximale N"=maxn_specifiek_tabel,
                "Hoofd versus maximale N"=maxn_vergelijking),
           "sensitiviteit_specifieke_LMM_maxN.xlsx")
if (nrow(maxn_vergelijking)>0) {
  p_maxn <- ggplot(maxn_vergelijking,
                   aes(x=estimate,y=predictor_label,color=variant,shape=variant)) +
    geom_vline(xintercept=0,linetype="dashed",color="grey45") +
    geom_point(position=position_dodge(width=.6)) +
    geom_errorbar(aes(xmin=conf.low,xmax=conf.high),
                  position=position_dodge(width=.6),width=.2) +
    facet_wrap(~uitkomst_label,scales="free_x") +
    labs(title="Specifieke LMM-effecten: gelijke subset en maximale beschikbare N",
         x="Predictor-tijd-effect (95% BI)",y=NULL,color=NULL,shape=NULL) +
    theme_minimal(base_size=10) + theme(legend.position="bottom")
  ggsave("forestplot_sensitiviteit_specifieke_LMM_maxN.png",
         p_maxn,width=13,height=8,dpi=300)
}
#---------------------------------------------------------------------
# 18. AIC-selectie met baseline- en delta-predictoren ####
# Veranderingen van alle biomarkers en MRI-maten tussen BL en FU1 worden
# berekend per jaar. Deze worden gebruikt om het uitkomstverloop van FU1 naar
# FU2 te modelleren. Zo voorspellen Δ-predictoren een latere uitkomstperiode.
# Voor sNfL en sGFAP is de delta op log2-schaal; andere maten zijn op ruwe schaal.
delta_raw_map <- c(NFL="NFL", GFAP="GFAP", nMUCCA="nMUCCA",
                   nLesionVol="nLesionVol", nTBV="nTBV", nDGMV="nDGMV",
                   Cortex_thickness="Cortex_thickness", Brain_PAD="Brain_PAD")
delta_cols <- paste0("delta_", names(delta_raw_map), "_std")
delta_label_map <- c(
  delta_NFL_std="Verandering sNfL (log2/jaar)", delta_GFAP_std="Verandering sGFAP (log2/jaar)",
  delta_nMUCCA_std="Verandering nMUCCA/jaar", delta_nLesionVol_std="Verandering nLV/jaar",
  delta_nTBV_std="Verandering nTBV/jaar", delta_nDGMV_std="Verandering nDGMV/jaar",
  delta_Cortex_thickness_std="Verandering corticale dikte/jaar", delta_Brain_PAD_std="Verandering Brain-PAD/jaar")

delta_wide <- ms_data_compleet %>%
  filter(TimePoint %in% c(1,2)) %>%
  select(patient_id, TimePoint, tijd_jaren_bl, all_of(unname(delta_raw_map))) %>%
  pivot_wider(names_from=TimePoint,
              values_from=c(tijd_jaren_bl,all_of(unname(delta_raw_map))),
              names_glue="{.value}_TP{TimePoint}")
duur_delta <- delta_wide$tijd_jaren_bl_TP2 - delta_wide$tijd_jaren_bl_TP1
for (nm in names(delta_raw_map)) {
  raw <- unname(delta_raw_map[[nm]])
  x1 <- delta_wide[[paste0(raw,"_TP1")]]
  x2 <- delta_wide[[paste0(raw,"_TP2")]]
  geldig <- is.finite(duur_delta) & duur_delta > 0 & !is.na(x1) & !is.na(x2)
  if (nm %in% c("NFL","GFAP")) geldig <- geldig & x1 > 0 & x2 > 0
  dx <- rep(NA_real_, nrow(delta_wide))
  if (nm %in% c("NFL","GFAP")) dx[geldig] <- (log2(x2[geldig])-log2(x1[geldig]))/duur_delta[geldig]
  else dx[geldig] <- (x2[geldig]-x1[geldig])/duur_delta[geldig]
  delta_wide[[paste0("delta_",nm)]] <- dx
}
delta_wide <- delta_wide %>%
  select(patient_id, starts_with("delta_")) %>%
  mutate(across(starts_with("delta_"), ~ as.numeric(scale(.x)))) %>%
  rename_with(~ paste0(.x,"_std"), starts_with("delta_"))

baseline_delta_covariaten <- ms_data_compleet %>% filter(TimePoint==1) %>%
  select(patient_id, leeftijd_bl_c, leeftijd_onset_bl_c, mstype_bl, therapyline_bl, gender_bl) %>%
  distinct(patient_id,.keep_all=TRUE)

# Gezamenlijke AIC-selectie van baseline- en delta-predictoren.
# Alle kandidaten gebruiken dezelfde analysegroep per uitkomst. Baselinewaarden
# en BL-FU1-veranderingen voorspellen het uitkomstverloop van FU1 naar FU2.
# Om de selectie uitvoerbaar en passend bij de beperkte cohortgrootte te houden,
# worden alle combinaties van maximaal drie predictoren vergeleken.
baseline_predictor_cols <- paste0(predictoren,"_BL")
baseline_predictor_wide <- ms_data_compleet %>% filter(TimePoint==1) %>%
  select(patient_id,all_of(predictoren)) %>%
  distinct(patient_id,.keep_all=TRUE) %>%
  rename_with(~ paste0(.x,"_BL"),all_of(predictoren))
predictor_pool_basis_delta <- c(baseline_predictor_cols,delta_cols)
predictor_pool_labels <- c(
  setNames(paste0(unname(label_predictor[predictoren])," (baseline)"),baseline_predictor_cols),
  setNames(unname(delta_label_map[delta_cols]),delta_cols))
gezamenlijke_aic_datasets <- list()
gezamenlijke_aic_resultaten <- list()
gezamenlijke_aic_modellen <- list()
for (outcome in uitkomsten) {
  fu1_tijd <- ms_data_compleet %>% filter(TimePoint==2) %>%
    select(patient_id,tijd_FU1=tijd_jaren_bl) %>% distinct(patient_id,.keep_all=TRUE)
  d <- ms_data_compleet %>% filter(TimePoint %in% c(2,3)) %>%
    select(patient_id,TimePoint,tijd_jaren_bl,all_of(outcome)) %>%
    left_join(fu1_tijd,by="patient_id") %>%
    mutate(tijd_na_FU1=tijd_jaren_bl-tijd_FU1) %>%
    inner_join(baseline_predictor_wide,by="patient_id") %>%
    inner_join(delta_wide,by="patient_id") %>%
    left_join(baseline_delta_covariaten,by="patient_id") %>%
    filter(is.finite(tijd_na_FU1),tijd_na_FU1>=0,
           !is.na(.data[[outcome]]),
           if_all(all_of(c(predictor_pool_basis_delta,"leeftijd_bl_c","leeftijd_onset_bl_c",
                           "mstype_bl","therapyline_bl","gender_bl")),~ !is.na(.)))
  ids_two_visits <- d %>% group_by(patient_id) %>%
    summarise(n_visits=n_distinct(TimePoint),.groups="drop") %>%
    filter(n_visits==2) %>% pull(patient_id)
  d <- d %>% filter(patient_id %in% ids_two_visits)
  gezamenlijke_aic_datasets[[outcome]] <- d
  if (n_distinct(d$patient_id)<25) next
  f0 <- as.formula(paste0(outcome," ~ tijd_na_FU1 + ",covariaten," + (1|patient_id)"))
  m0 <- tryCatch(lmer(f0,data=d,REML=FALSE),error=function(e) NULL)
  subsets_per_grootte <- lapply(1:3,function(k) combn(predictor_pool_basis_delta,k,simplify=FALSE))
  alle_subsets <- do.call(c,subsets_per_grootte)
  for (subset in alle_subsets) {
    f <- as.formula(paste0(outcome," ~ tijd_na_FU1 * (",paste(subset,collapse=" + "),") + ",
                           covariaten," + (1|patient_id)"))
    m <- tryCatch(lmer(f,data=d,REML=FALSE),error=function(e) NULL)
    if (is.null(m)) next
    status_model <- status_lmm(m)
    lrt <- if (!is.null(m0)) tryCatch(anova(m0,m),error=function(e) NULL) else NULL
    dfcol <- if (!is.null(lrt)) intersect(c("Df","Chi Df"),names(lrt)) else character()
    rr <- tryCatch(performance::r2_nakagawa(m),error=function(e) NULL)
    conv_messages <- m@optinfo$conv$lme4$messages
    conv_code <- m@optinfo$conv$opt
    model_key <- paste(outcome,paste(subset,collapse="+"),sep="_")
    gezamenlijke_aic_modellen[[model_key]] <- m
    gezamenlijke_aic_resultaten[[model_key]] <- tibble(
      uitkomst=outcome,predictoren=paste(subset,collapse=" + "),
      predictoren_label=paste(unname(predictor_pool_labels[subset]),collapse=" + "),
      n_predictoren=length(subset),n_patienten=n_model_patienten(m),
      n_observaties=n_model_observaties(m),AIC=AIC(m),BIC=BIC(m),
      R2_marginaal=if(is.null(rr)) NA_real_ else as.numeric(rr$R2_marginal),
      R2_conditioneel=if(is.null(rr)) NA_real_ else as.numeric(rr$R2_conditional),
      LRT_chi_kwadraat=if(!is.null(lrt)&&nrow(lrt)>=2&&"Chisq"%in%names(lrt)) as.numeric(lrt$Chisq[2]) else NA_real_,
      LRT_df=if(!is.null(lrt)&&nrow(lrt)>=2&&length(dfcol)) as.numeric(lrt[[dfcol[1]]][2]) else NA_real_,
      LRT_p=if(!is.null(lrt)&&nrow(lrt)>=2&&"Pr(>Chisq)"%in%names(lrt)) as.numeric(lrt[["Pr(>Chisq)"]][2]) else NA_real_,
      singulier=lme4::isSingular(m),
      convergent=is.null(conv_messages)&&(is.null(conv_code)||all(conv_code==0)),
      convergentie_melding=if(is.null(conv_messages)) "" else paste(conv_messages,collapse="; "))
  }
}
gezamenlijke_aic_tabel <- bind_rows(gezamenlijke_aic_resultaten)
if (nrow(gezamenlijke_aic_tabel)>0) {
  gezamenlijke_aic_tabel <- gezamenlijke_aic_tabel %>% group_by(uitkomst) %>%
    mutate(delta_AIC=AIC-min(AIC,na.rm=TRUE),LRT_p_adjusted_BH=p.adjust(LRT_p,method="BH")) %>% ungroup()
  gezamenlijke_aic_top10 <- gezamenlijke_aic_tabel %>% group_by(uitkomst) %>%
    arrange(AIC,n_predictoren,.by_group=TRUE) %>%
    filter(row_number()<=10 | delta_AIC<=2) %>% ungroup()
  gezamenlijke_aic_beste <- gezamenlijke_aic_tabel %>% group_by(uitkomst) %>%
    arrange(AIC,n_predictoren,.by_group=TRUE) %>% slice_head(n=1) %>% ungroup()
  # Patientgebonden 5-fold cross-validatie op dezelfde complete-case subsets;
  # omvat zowel de geselecteerde combinaties als het nulmodel.
  set.seed(20261118)
  gezamenlijke_cv_voorspellingen <- list()
  for (oo in names(gezamenlijke_aic_datasets)) {
    dd0 <- gezamenlijke_aic_datasets[[oo]]
    ids_cv <- unique(dd0$patient_id); k_cv <- min(5L,length(ids_cv))
    if (k_cv < 2L) next
    folds_cv <- tibble(patient_id=sample(ids_cv),cv_fold=rep(seq_len(k_cv),length.out=length(ids_cv)))
    dd <- dd0 %>% left_join(folds_cv,by="patient_id")
    kandidaten <- gezamenlijke_aic_top10 %>% filter(uitkomst==oo)
    formules <- c(list("(geen predictor)"=as.formula(paste0(oo," ~ tijd_na_FU1 + ",covariaten," + (1|patient_id)"))),
                  setNames(lapply(kandidaten$predictoren,function(vv) {
                    vv <- trimws(strsplit(vv," + ",fixed=TRUE)[[1]])
                    as.formula(paste0(oo," ~ tijd_na_FU1 * (",paste(vv,collapse=" + "),") + ",covariaten," + (1|patient_id)"))
                  }),kandidaten$predictoren))
    for (nm in names(formules)) for (fold in seq_len(k_cv)) {
      tr <- filter(dd,cv_fold!=fold); te <- filter(dd,cv_fold==fold)
      mod <- tryCatch(lmer(formules[[nm]],data=tr,REML=FALSE),error=function(e) NULL)
      if (is.null(mod)) next
      ok <- complete.cases(te[,all.vars(formules[[nm]]),drop=FALSE]); te <- te[ok,,drop=FALSE]
      if (!nrow(te)) next
      pr <- tryCatch(as.numeric(predict(mod,newdata=te,re.form=NA,allow.new.levels=TRUE)),
                     error=function(e) rep(NA_real_,nrow(te)))
      gezamenlijke_cv_voorspellingen[[paste(oo,nm,fold)]] <- tibble(
        uitkomst=oo,predictoren=nm,patient_id=te$patient_id,cv_fold=fold,
        geobserveerd=te[[oo]],voorspeld=pr)
    }
  }
  gezamenlijke_cv_long <- bind_rows(gezamenlijke_cv_voorspellingen)
  gezamenlijke_cv_tabel <- if (nrow(gezamenlijke_cv_long)>0) gezamenlijke_cv_long %>%
    filter(is.finite(geobserveerd),is.finite(voorspeld)) %>%
    group_by(uitkomst,predictoren) %>% summarise(
      CV_RMSE=sqrt(mean((geobserveerd-voorspeld)^2)),
      CV_MAE=mean(abs(geobserveerd-voorspeld)),
      CV_R2=if(sum((geobserveerd-mean(geobserveerd))^2)>0)
        1-sum((geobserveerd-voorspeld)^2)/sum((geobserveerd-mean(geobserveerd))^2) else NA_real_,
      n_patienten=n_distinct(patient_id),n_observaties=n(),n_CV_folds=n_distinct(cv_fold),
      .groups="drop") else tibble(uitkomst=character(),predictoren=character(),
                                  CV_RMSE=double(),CV_MAE=double(),CV_R2=double(),n_patienten=integer(),
                                  n_observaties=integer(),n_CV_folds=integer())
  if (nrow(gezamenlijke_cv_tabel)>0) gezamenlijke_cv_tabel <- gezamenlijke_cv_tabel %>% group_by(uitkomst) %>%
    mutate(CV_RMSE_nul=CV_RMSE[predictoren=="(geen predictor)" ][1],
           CV_R2_nul=CV_R2[predictoren=="(geen predictor)" ][1]) %>% ungroup()
  gezamenlijke_aic_coefs <- list()
  for (i in seq_len(nrow(gezamenlijke_aic_beste))) {
    rr <- gezamenlijke_aic_beste[i,]
    model_key <- paste(rr$uitkomst,gsub(" ","",rr$predictoren),sep="_")
    mm <- gezamenlijke_aic_modellen[[model_key]]
    if (is.null(mm)) next
    co <- broom.mixed::tidy(mm,effects="fixed",conf.int=TRUE) %>%
      filter(grepl("^tijd_na_FU1:",term)|grepl(":tijd_na_FU1$",term)) %>%
      mutate(predictor=sub("^tijd_na_FU1:","",term),
             predictor=sub(":tijd_na_FU1$","",predictor),
             predictor_label=unname(predictor_pool_labels[predictor])) %>%
      transmute(uitkomst=rr$uitkomst,predictor,predictor_label,estimate,conf.low,conf.high,p.value,
                n_patienten=rr$n_patienten,convergent=rr$convergent,singulier=rr$singulier)
    gezamenlijke_aic_coefs[[rr$uitkomst]] <- co
  }
  gezamenlijke_aic_coef_tabel <- bind_rows(gezamenlijke_aic_coefs)
  gezamenlijke_aic_top10 <- gezamenlijke_aic_top10 %>%
    left_join(gezamenlijke_cv_tabel,by=c("uitkomst","predictoren"))
  write_xlsx(list("Alle combinaties"=gezamenlijke_aic_tabel,
                  "Top 10 per uitkomst"=gezamenlijke_aic_top10,
                  "Cross-validatie"=gezamenlijke_cv_tabel,
                  "CV voorspellingen"=gezamenlijke_cv_long,
                  "Laagste AIC per uitkomst"=gezamenlijke_aic_beste,
                  "Interacties beste modellen"=gezamenlijke_aic_coef_tabel),
             "aanvullend_predictorcombinaties_baseline_en_delta_AIC.xlsx")
  gezamenlijke_aic_top10_plot <- gezamenlijke_aic_top10 %>% mutate(uitkomst_label=factor(unname(label_uitkomst[as.character(uitkomst)]),levels=uitkomst_labels_plotvolgorde))
  p_gezamenlijke_delta <- ggplot(gezamenlijke_aic_top10_plot,
                                 aes(x=delta_AIC,y=reorder(predictoren_label,-delta_AIC),fill=delta_AIC<=2)) +
    geom_col(show.legend=FALSE) + facet_wrap(~uitkomst_label,scales="free_y") +
    scale_x_continuous(limits=c(0,NA),breaks=scales::breaks_pretty(n=5)) +
    labs(title="AIC-rangschikking van baseline- en delta-predictorcombinaties",
         x="ΔAIC ten opzichte van het beste model",y=NULL) + theme_minimal(base_size=9)
  ggsave("AIC_baseline_en_delta_predictorcombinaties.png",p_gezamenlijke_delta,
         width=13,height=10,dpi=300)
  if (nrow(gezamenlijke_aic_coef_tabel)>0) {
    gezamenlijke_aic_coef_plot <- gezamenlijke_aic_coef_tabel %>% mutate(uitkomst_label=factor(unname(label_uitkomst[as.character(uitkomst)]),levels=uitkomst_labels_plotvolgorde))
    p_gezamenlijke_coefs <- ggplot(gezamenlijke_aic_coef_plot,
                                   aes(x=estimate,y=reorder(predictor_label,estimate))) +
      geom_vline(xintercept=0,linetype="dashed",color="grey45") +
      geom_point() + geom_errorbar(aes(xmin=conf.low,xmax=conf.high),width=.2) +
      facet_wrap(~uitkomst_label,scales="free_x") +
      labs(title="Predictor-tijd-effecten in de modellen met laagste AIC",
           x="Effect op verandering van FU1 tot FU2 (95% BI)",y=NULL) + theme_minimal(base_size=10)
    ggsave("forestplot_baseline_en_delta_laagste_AIC.png",p_gezamenlijke_coefs,
           width=13,height=7,dpi=300)
  }
}

#---------------------------------------------------------------------
# 19. Combinaties van jaarlijkse Δ-predictoren en longitudinale uitkomsten ####
delta_combi_datasets <- list()
delta_combi_resultaten <- list()
delta_combi_modellen <- list()
delta_specifieke_modellen <- list()
delta_volledige_modellen <- list()
for (outcome in uitkomsten) {
  fu1_tijd <- ms_data_compleet %>% filter(TimePoint==2) %>%
    select(patient_id,tijd_FU1=tijd_jaren_bl) %>% distinct(patient_id,.keep_all=TRUE)
  d <- ms_data_compleet %>% filter(TimePoint %in% c(2,3)) %>%
    select(patient_id,TimePoint,tijd_jaren_bl,all_of(outcome)) %>%
    left_join(fu1_tijd,by="patient_id") %>%
    mutate(tijd_na_FU1=tijd_jaren_bl-tijd_FU1) %>%
    inner_join(delta_wide,by="patient_id") %>%
    left_join(baseline_delta_covariaten,by="patient_id") %>%
    filter(!is.na(.data[[outcome]]),is.finite(tijd_na_FU1),
           if_all(all_of(c(delta_cols,"leeftijd_bl_c","leeftijd_onset_bl_c","mstype_bl","therapyline_bl","gender_bl")),~ !is.na(.)))
  ids_2bezoeken <- d %>% group_by(patient_id) %>%
    summarise(n_bezoeken=n_distinct(TimePoint),.groups="drop") %>%
    filter(n_bezoeken==2) %>% pull(patient_id)
  d <- d %>% filter(patient_id %in% ids_2bezoeken)
  delta_combi_datasets[[outcome]] <- d
  if (n_distinct(d$patient_id)<25) next
  f0 <- as.formula(paste0(outcome," ~ tijd_na_FU1 + ",covariaten," + (1|patient_id)"))
  m0 <- tryCatch(lmer(f0,data=d,REML=FALSE),error=function(e) NULL)
  for (k in seq_along(delta_cols)) for (subset in combn(delta_cols,k,simplify=FALSE)) {
    f <- as.formula(paste0(outcome," ~ tijd_na_FU1 * (",paste(subset,collapse=" + "),") + ",covariaten," + (1|patient_id)"))
    m <- tryCatch(lmer(f,data=d,REML=FALSE),error=function(e) NULL)
    if (is.null(m)) next
    model_key <- paste(outcome,paste(subset,collapse="+"),sep="_")
    delta_combi_modellen[[model_key]] <- m
    if (length(subset)==1) delta_specifieke_modellen[[paste(outcome,subset,sep="||")]] <- m
    if (length(subset)==length(delta_cols)) delta_volledige_modellen[[outcome]] <- m
    lrt <- if (!is.null(m0)) tryCatch(anova(m0,m),error=function(e) NULL) else NULL
    dfcol <- if (!is.null(lrt)) intersect(c("Df","Chi Df"),names(lrt)) else character()
    rr <- tryCatch(performance::r2_nakagawa(m),error=function(e) NULL)
    delta_combi_resultaten[[paste(outcome,paste(subset,collapse="+"),sep="_")]] <- tibble(
      uitkomst=outcome,predictoren=paste(subset,collapse=" + "),n_predictoren=length(subset),
      n_patienten=n_model_patienten(m),n_observaties=n_model_observaties(m),AIC=AIC(m),BIC=BIC(m),
      R2_marginaal=if(is.null(rr)) NA_real_ else as.numeric(rr$R2_marginal),
      R2_conditioneel=if(is.null(rr)) NA_real_ else as.numeric(rr$R2_conditional),
      LRT_chi_kwadraat=if(!is.null(lrt)&&nrow(lrt)>=2&&"Chisq"%in%names(lrt)) as.numeric(lrt$Chisq[2]) else NA_real_,
      LRT_df=if(!is.null(lrt)&&nrow(lrt)>=2&&length(dfcol)) as.numeric(lrt[[dfcol[1]]][2]) else NA_real_,
      LRT_p=if(!is.null(lrt)&&nrow(lrt)>=2&&"Pr(>Chisq)"%in%names(lrt)) as.numeric(lrt[["Pr(>Chisq)"]][2]) else NA_real_)
  }
}

# Expliciete rapportage van de 24 specifieke delta-LMM's en de drie
# combinatiemodellen met alle acht delta-predictoren tegelijk. De specifieke
# modellen gebruiken per uitkomst dezelfde complete-case dataset als het
# volledige combinatiemodel, zodat AIC en effecten eerlijk te vergelijken zijn.
haal_delta_interactie <- function(model,outcome,predictor,modeltype) {
  if (is.null(model)) return(tibble())
  termen <- c(paste0("tijd_na_FU1:",predictor),paste0(predictor,":tijd_na_FU1"))
  broom.mixed::tidy(model,effects="fixed",conf.int=TRUE) %>%
    filter(term %in% termen) %>%
    transmute(uitkomst=outcome,predictor=predictor,
              predictor_label=unname(delta_label_map[predictor]),modeltype=modeltype,
              estimate,conf.low,conf.high,p.value,
              n_patienten=n_model_patienten(model),n_observaties=n_model_observaties(model),
              AIC=AIC(model),BIC=BIC(model),
              convergent=is.null(model@optinfo$conv$lme4$messages),
              singulier=lme4::isSingular(model))
}
delta_specifiek_tabel <- bind_rows(lapply(names(delta_specifieke_modellen),function(key) {
  delen <- strsplit(key,"||",fixed=TRUE)[[1]]
  haal_delta_interactie(delta_specifieke_modellen[[key]],delen[1],delen[2],"Specifiek")
}))
delta_combi_effecten <- bind_rows(lapply(names(delta_volledige_modellen),function(outcome) {
  model <- delta_volledige_modellen[[outcome]]
  bind_rows(lapply(delta_cols,function(predictor)
    haal_delta_interactie(model,outcome,predictor,"Alle delta-predictoren samen")))
}))
if (nrow(delta_specifiek_tabel)) delta_specifiek_tabel <- delta_specifiek_tabel %>%
  group_by(uitkomst) %>% mutate(p_adjusted_BH=p.adjust(p.value,method="BH")) %>% ungroup()
if (nrow(delta_combi_effecten)) delta_combi_effecten <- delta_combi_effecten %>%
  group_by(uitkomst) %>% mutate(p_adjusted_BH=p.adjust(p.value,method="BH")) %>% ungroup()
delta_combi_modeltabel <- bind_rows(lapply(names(delta_volledige_modellen),function(outcome) {
  model <- delta_volledige_modellen[[outcome]]
  rr <- tryCatch(performance::r2_nakagawa(model),error=function(e) NULL)
  tibble(uitkomst=outcome,n_patienten=n_model_patienten(model),
         n_observaties=n_model_observaties(model),AIC=AIC(model),BIC=BIC(model),
         R2_marginaal=if(is.null(rr)) NA_real_ else as.numeric(rr$R2_marginal),
         R2_conditioneel=if(is.null(rr)) NA_real_ else as.numeric(rr$R2_conditional),
         convergent=is.null(model@optinfo$conv$lme4$messages),
         singulier=lme4::isSingular(model),
         predictoren=paste(unname(delta_label_map[delta_cols]),collapse=" + "))
}))
if (nrow(delta_specifiek_tabel)>0 || nrow(delta_combi_modeltabel)>0) {
  write_xlsx(list("Specifieke delta-LMMs"=delta_specifiek_tabel,
                  "Alle delta-predictoren combi"=delta_combi_effecten,
                  "Combi-model per uitkomst"=delta_combi_modeltabel),
             "aanvullend_delta_specifieke_en_combi_LMM.xlsx")
  if (nrow(delta_specifiek_tabel)>0) {
    delta_specifiek_plot <- delta_specifiek_tabel %>%
      mutate(uitkomst_label=factor(unname(label_uitkomst[as.character(uitkomst)]),
                                   levels=uitkomst_labels_plotvolgorde))
    p_delta_specifiek <- ggplot(delta_specifiek_plot,
                                aes(x=estimate,y=reorder(predictor_label,estimate))) +
      geom_vline(xintercept=0,linetype="dashed",color="grey45") +
      geom_point() + geom_errorbar(aes(xmin=conf.low,xmax=conf.high),width=.2) +
      facet_wrap(~uitkomst_label,scales="free_x") +
      labs(title="Predictor-tijd-effecten van jaarlijkse predictorverandering: specifieke LMM's",
           x="Effect op uitkomstverandering van FU1 tot FU2 (95% BI)",y=NULL) +
      theme_minimal(base_size=10)
    ggsave("forestplot_delta_specifieke_LMMs.png",p_delta_specifiek,
           width=13,height=8,dpi=300)
  }
  if (nrow(delta_combi_effecten)>0) {
    delta_combi_plot <- delta_combi_effecten %>%
      mutate(uitkomst_label=factor(unname(label_uitkomst[as.character(uitkomst)]),
                                   levels=uitkomst_labels_plotvolgorde))
    p_delta_combi <- ggplot(delta_combi_plot,
                            aes(x=estimate,y=reorder(predictor_label,estimate))) +
      geom_vline(xintercept=0,linetype="dashed",color="grey45") +
      geom_point() + geom_errorbar(aes(xmin=conf.low,xmax=conf.high),width=.2) +
      facet_wrap(~uitkomst_label,scales="free_x") +
      labs(title="Predictor-tijd-effecten van jaarlijkse predictorverandering: combinatie-LMM",
           x="Effect op uitkomstverandering van FU1 tot FU2 (95% BI)",y=NULL) +
      theme_minimal(base_size=10)
    ggsave("forestplot_delta_combi_LMM.png",p_delta_combi,width=13,height=8,dpi=300)
  }
  for (outcome in names(delta_volledige_modellen))
    maak_residu_qq(delta_volledige_modellen[[outcome]],
                   paste("Combi-LMM met alle delta-predictoren:",unname(label_uitkomst[outcome])))
}

delta_combi_tabel <- bind_rows(delta_combi_resultaten)
if (nrow(delta_combi_tabel)>0) {
  delta_combi_tabel <- delta_combi_tabel %>% group_by(uitkomst) %>%
    mutate(delta_AIC=AIC-min(AIC,na.rm=TRUE),LRT_p_adjusted_BH=p.adjust(LRT_p,method="BH")) %>% ungroup()
  delta_combi_top10 <- delta_combi_tabel %>% group_by(uitkomst) %>%
    arrange(delta_AIC,AIC,n_predictoren,.by_group=TRUE) %>%
    filter(row_number()<=10 | delta_AIC<=2) %>% ungroup()
  label_delta_combinatie <- function(x) vapply(strsplit(x," + ",fixed=TRUE),function(vars)
    paste(unname(delta_label_map[trimws(vars)]),collapse=" + "),character(1))
  delta_combi_tabel <- delta_combi_tabel %>% mutate(predictoren_label=label_delta_combinatie(predictoren))
  delta_combi_top10 <- delta_combi_tabel %>% group_by(uitkomst) %>%
    arrange(delta_AIC,AIC,n_predictoren,.by_group=TRUE) %>%
    filter(row_number()<=10 | delta_AIC<=2) %>% ungroup()
  set.seed(20261107)
  delta_cv_folds <- lapply(delta_combi_datasets, function(dd) {
    ids <- unique(dd$patient_id); kk <- min(5,length(ids))
    tibble(patient_id=sample(ids),cv_fold=rep(seq_len(kk),length.out=length(ids)))
  })
  delta_cv_predictions <- list()
  for (ii in seq_len(nrow(delta_combi_top10))) {
    rr <- delta_combi_top10[ii,]; oo <- rr$uitkomst
    vars <- trimws(strsplit(rr$predictoren," + ",fixed=TRUE)[[1]])
    ff <- as.formula(paste0(oo," ~ tijd_na_FU1 * (",paste(vars,collapse=" + "),") + ",covariaten," + (1|patient_id)"))
    dd <- delta_combi_datasets[[oo]] %>% left_join(delta_cv_folds[[oo]],by="patient_id")
    for (fold in sort(unique(dd$cv_fold))) {
      train <- filter(dd,cv_fold!=fold); test <- filter(dd,cv_fold==fold)
      mm <- tryCatch(lmer(ff,data=train,REML=FALSE),error=function(e) NULL)
      if (is.null(mm)) next
      valid <- complete.cases(test[,all.vars(ff),drop=FALSE]); test <- test[valid,,drop=FALSE]
      if (!nrow(test)) next
      pred <- tryCatch(as.numeric(predict(mm,newdata=test,re.form=NA,allow.new.levels=TRUE)),
                       error=function(e) rep(NA_real_,nrow(test)))
      delta_cv_predictions[[paste(ii,fold)]] <- tibble(uitkomst=oo,predictoren=rr$predictoren,
                                                       patient_id=test$patient_id,cv_fold=fold,geobserveerd=test[[oo]],voorspeld=pred)
    }
  }
  for (oo in names(delta_combi_datasets)) {
    dd <- delta_combi_datasets[[oo]] %>% left_join(delta_cv_folds[[oo]],by="patient_id")
    ff0 <- as.formula(paste0(oo," ~ tijd_na_FU1 + ",covariaten," + (1|patient_id)"))
    for (fold in sort(unique(dd$cv_fold))) {
      train <- filter(dd,cv_fold!=fold); test <- filter(dd,cv_fold==fold)
      mm <- tryCatch(lmer(ff0,data=train,REML=FALSE),error=function(e) NULL)
      if (is.null(mm)) next
      valid <- complete.cases(test[,all.vars(ff0),drop=FALSE]); test <- test[valid,,drop=FALSE]
      if (!nrow(test)) next
      pred <- tryCatch(as.numeric(predict(mm,newdata=test,re.form=NA,allow.new.levels=TRUE)),
                       error=function(e) rep(NA_real_,nrow(test)))
      delta_cv_predictions[[paste("null",oo,fold)]] <- tibble(uitkomst=oo,
                                                              predictoren="(geen Δ-predictor)",patient_id=test$patient_id,cv_fold=fold,
                                                              geobserveerd=test[[oo]],voorspeld=pred)
    }
  }
  delta_cv_long <- bind_rows(delta_cv_predictions)
  delta_cv_tabel <- if (nrow(delta_cv_long)>0) delta_cv_long %>%
    filter(is.finite(geobserveerd),is.finite(voorspeld)) %>%
    group_by(uitkomst,predictoren) %>% summarise(
      CV_RMSE=sqrt(mean((geobserveerd-voorspeld)^2)),CV_MAE=mean(abs(geobserveerd-voorspeld)),
      CV_R2=if (sum((geobserveerd-mean(geobserveerd))^2)>0)
        1-sum((geobserveerd-voorspeld)^2)/sum((geobserveerd-mean(geobserveerd))^2) else NA_real_,
      n_patienten=n_distinct(patient_id),n_observaties=n(),
      n_CV_folds=n_distinct(cv_fold),n_voorspellingen=n(),.groups="drop") else
        tibble(uitkomst=character(),predictoren=character(),CV_RMSE=double(),CV_MAE=double(),CV_R2=double(),
               n_patienten=integer(),n_observaties=integer(),n_CV_folds=integer(),n_voorspellingen=integer())
  delta_cv_tabel <- delta_cv_tabel %>% group_by(uitkomst) %>%
    mutate(CV_RMSE_nul=CV_RMSE[predictoren=="(geen Δ-predictor)"][1],
           CV_MAE_nul=CV_MAE[predictoren=="(geen Δ-predictor)"][1],
           CV_R2_nul=CV_R2[predictoren=="(geen Δ-predictor)"][1],
           verschil_CV_RMSE_vs_nul=CV_RMSE-CV_RMSE_nul,
           verschil_CV_MAE_vs_nul=CV_MAE-CV_MAE_nul) %>% ungroup()
  delta_combi_top10 <- delta_combi_top10 %>%
    left_join(delta_cv_tabel,by=c("uitkomst","predictoren")) %>%
    mutate(CV_status=if_else(is.finite(CV_RMSE),"5-fold CV berekend",
                             "Geen geldige CV-voorspellingen beschikbaar"))
  write_xlsx(list("Alle combinaties"=delta_combi_tabel,"Top 10 per uitkomst"=delta_combi_top10,
                  "Cross-validatie"=delta_cv_tabel),
             "aanvullend_delta_predictorcombinaties_AIC.xlsx")
  delta_combi_top10_plot <- delta_combi_top10 %>% mutate(uitkomst_label=factor(unname(label_uitkomst[as.character(uitkomst)]),levels=uitkomst_labels_plotvolgorde))
  p_delta_models <- ggplot(delta_combi_top10_plot,
                           aes(x=delta_AIC,y=reorder(predictoren_label,-delta_AIC),fill=delta_AIC<2)) +
    geom_col(show.legend=FALSE) + facet_wrap(~uitkomst_label,scales="free_y") +
    scale_x_continuous(limits=c(0,NA),breaks=scales::breaks_pretty(n=5)) +
    labs(title="Jaarlijkse delta-predictorcombinaties gerangschikt op ΔAIC",
         x="ΔAIC ten opzichte van het beste model",y=NULL) + theme_minimal(base_size=9)
  ggsave("delta_AIC_jaarlijkse_predictorveranderingen.png",p_delta_models,width=13,height=10,dpi=300)
  if (nrow(delta_cv_tabel)>0) {
    delta_cv_plot <- delta_cv_tabel %>% mutate(
      model_label=if_else(predictoren=="(geen Δ-predictor)","Nulmodel zonder Δ-predictor",
                          vapply(strsplit(predictoren," + ",fixed=TRUE),function(vars)
                            paste(unname(delta_label_map[trimws(vars)]),collapse=" + "),character(1))),
      cv_status=case_when(predictoren=="(geen Δ-predictor)" ~ "Nulmodel",
                          CV_RMSE<CV_RMSE_nul ~ "Lagere RMSE dan nulmodel",TRUE ~ "Hogere of gelijke RMSE"),
      uitkomst_label=factor(unname(label_uitkomst[as.character(uitkomst)]),levels=uitkomst_labels_plotvolgorde)) %>%
      left_join(delta_combi_tabel %>% select(uitkomst,predictoren,delta_AIC),
                by=c("uitkomst","predictoren")) %>%
      mutate(model_key=paste(uitkomst,model_label,sep="::"))
    delta_cv_levels <- delta_cv_plot %>% arrange(uitkomst_label,desc(is.na(delta_AIC)),desc(delta_AIC)) %>% pull(model_key)
    delta_cv_plot$model_key <- factor(delta_cv_plot$model_key,levels=unique(delta_cv_levels))
    p_delta_cv <- ggplot(delta_cv_plot,
                         aes(x=CV_RMSE,y=model_key,fill=cv_status)) +
      geom_col(show.legend=FALSE) + facet_wrap(~uitkomst_label,scales="free_y") +
      scale_fill_manual(values=c("Lagere RMSE dan nulmodel"="#2166AC",
                                 "Hogere of gelijke RMSE"="#B2182B","Nulmodel"="grey60"),guide="none") +
      scale_y_discrete(labels=setNames(delta_cv_plot$model_label,delta_cv_plot$model_key)) +
      labs(title="Cross-validatie: RMSE van delta-combinaties, gerangschikt op ΔAIC",
           x="RMSE in test-folds (lager is beter)",y=NULL) + theme_minimal(base_size=9)
    ggsave("crossvalidatie_delta_predictorcombinaties.png",p_delta_cv,width=12,height=9,dpi=300)
  }
}

#---------------------------------------------------------------------
# 20. Extra strenge complete-case sensitiviteitsanalyse ####
# Extra strenge complete-case sensitiviteitsanalyse:
# alle predictoren en covariaten op baseline en alle drie uitkomsten op BL, FU1 en FU2.
ids_all_predictoren_bl <- ms_data_compleet %>% filter(TimePoint==1,
                                                      if_all(all_of(predictoren), ~ !is.na(.))) %>% pull(patient_id) %>% unique()
covariaten_baseline_strikt <- c("leeftijd_bl_c", "leeftijd_onset_bl_c", "mstype_bl",
                                "therapyline_bl", "gender_bl")
ids_covariaten_bl <- ms_data_compleet %>% filter(TimePoint==1,
                                                 if_all(all_of(covariaten_baseline_strikt), ~ !is.na(.))) %>%
  pull(patient_id) %>% unique()
ids_all_outcomes_visits <- ms_data_compleet %>% filter(TimePoint %in% c(1,2,3)) %>%
  group_by(patient_id) %>%
  summarise(alle_bezoeken=all(c(1,2,3) %in% TimePoint),
            alle_uitkomsten=all(if_all(all_of(uitkomsten), ~ !is.na(.))), .groups="drop") %>%
  filter(alle_bezoeken, alle_uitkomsten) %>% pull(patient_id)
ids_strikt <- Reduce(intersect, list(ids_all_predictoren_bl, ids_covariaten_bl,
                                     ids_all_outcomes_visits))
strikt_resultaten <- list()
if (length(ids_strikt) >= 20) {
  predictoren_bl <- ms_data_compleet %>% filter(TimePoint==1, patient_id %in% ids_strikt) %>%
    select(patient_id, all_of(predictoren)) %>% distinct(patient_id, .keep_all=TRUE) %>%
    rename_with(~ paste0(.x, "_BL"), all_of(predictoren))
  for (outcome in uitkomsten) {
    dat_strikt <- ms_data_compleet %>% filter(patient_id %in% ids_strikt, TimePoint %in% c(1,2,3)) %>%
      left_join(predictoren_bl, by="patient_id")
    for (predictor in predictoren) {
      predictor_bl <- paste0(predictor, "_BL")
      f <- as.formula(paste0(outcome, " ~ tijd_jaren_bl * ", predictor_bl, " + ", covariaten,
                             " + (1 + tijd_jaren_bl | patient_id)"))
      fs <- as.formula(paste0(outcome, " ~ tijd_jaren_bl * ", predictor_bl, " + ", covariaten,
                              " + (1 | patient_id)"))
      m <- draai_lmm(dat_strikt, f, fs)
      if (is.null(m$model)) next
      co <- broom.mixed::tidy(m$model, effects="fixed", conf.int=TRUE) %>%
        filter(term==paste0("tijd_jaren_bl:", predictor_bl))
      if (nrow(co)==1) strikt_resultaten[[paste(outcome,predictor)]] <- co %>%
        transmute(uitkomst=outcome, predictor=predictor, estimate, conf.low, conf.high,
                  p.value, n_patienten=n_model_patienten(m$model),
                  n_observaties=n_model_observaties(m$model),
                  model_type=m$model_type,
                  inclusie="Alle predictoren en covariaten op BL; alle uitkomsten op BL, FU1 en FU2")
    }
  }
}
strikt_tabel <- bind_rows(strikt_resultaten)
write_xlsx(strikt_tabel, "sensitiviteit_LMM_alle_predictoren_en_uitkomsten_compleet.xlsx")
if (nrow(strikt_tabel)>0) {
  strikt_plot <- strikt_tabel %>% mutate(
    predictor_label=unname(label_predictor[predictor]),
    uitkomst_label=unname(label_uitkomst[uitkomst]),
    panel_label=paste(uitkomst_label,predictor_label,sep=" — "))
  p_strikt <- ggplot(strikt_plot, aes(x=estimate, y=predictor_label)) +
    geom_vline(xintercept=0, linetype="dashed", color="grey40") +
    geom_point() + geom_errorbar(aes(xmin=conf.low, xmax=conf.high), width=.2) +
    facet_wrap(~panel_label, scales="free", ncol=3) +
    scale_x_continuous(breaks=scales::breaks_pretty(n=4)) +
    labs(title="Predictor-tijd-effecten in de strenge complete-case LMM's",
         x="Predictor × tijd effect (95% BI)", y=NULL) + theme_minimal()
  ggsave("forestplot_sensitiviteit_alle_predictoren_compleet.png", p_strikt,
         width=14, height=13, dpi=300)
}



#---------------------------------------------------------------------
# 21. Log-uitkomstsensitiviteit voor 9-HPT en T25FWT ####
# De primaire modellen blijven op de oorspronkelijke schaal; deze modellen
# toetsen of log-uitkomsten de residudiagnostiek en conclusies beïnvloeden.
log_residu_resultaten <- list()
for (uitkomst_log in c("HPT9", "T25FWT")) {
  log_uitkomst <- paste0("log_", uitkomst_log)
  data_log <- ms_data_compleet %>%
    mutate(!!log_uitkomst := if_else(.data[[uitkomst_log]] > 0,
                                     log(.data[[uitkomst_log]]), NA_real_))
  for (predictor_log in predictoren) {
    data_spec <- filter_hoofd(data_log, predictor_log, log_uitkomst)
    f_vol <- as.formula(paste0(log_uitkomst, " ~ tijd_jaren_bl * ", predictor_log,
                               " + ", covariaten, " + (1 + tijd_jaren_bl | patient_id)"))
    f_simpel <- as.formula(paste0(log_uitkomst, " ~ tijd_jaren_bl * ", predictor_log,
                                  " + ", covariaten, " + (1 | patient_id)"))
    fit_spec <- draai_lmm(data_spec, f_vol, f_simpel)
    if (is.null(fit_spec$model)) next
    term_zoek <- paste0("tijd_jaren_bl:", predictor_log)
    co <- broom.mixed::tidy(fit_spec$model, effects="fixed", conf.int=TRUE) %>%
      filter(.data$term == .env$term_zoek)
    if (nrow(co)==1) log_residu_resultaten[[paste("specifiek", uitkomst_log, predictor_log)]] <-
      co %>% transmute(uitkomst=uitkomst_log, predictor=predictor_log, type="Specifiek",
                       estimate, conf.low, conf.high, p.value,
                       n_patienten=n_model_patienten(fit_spec$model),
                       n_observaties=nobs(fit_spec$model), model_type="LMM op log-uitkomst")
  }
  
  ids_bl <- data_log %>% filter(TimePoint==1, !is.na(.data[[log_uitkomst]]),
                                if_all(all_of(predictoren), ~ !is.na(.))) %>% pull(patient_id) %>% unique()
  ids_fu1 <- data_log %>% filter(TimePoint==2, !is.na(.data[[log_uitkomst]])) %>%
    pull(patient_id) %>% unique()
  data_combi <- data_log %>% filter(patient_id %in% intersect(ids_bl, ids_fu1),
                                    !is.na(.data[[log_uitkomst]]))
  f_combi_vol <- as.formula(paste0(log_uitkomst, " ~ tijd_jaren_bl * (",
                                   paste(predictoren, collapse=" + "), ") + ", covariaten,
                                   " + (1 + tijd_jaren_bl | patient_id)"))
  f_combi_simpel <- as.formula(paste0(log_uitkomst, " ~ tijd_jaren_bl * (",
                                      paste(predictoren, collapse=" + "), ") + ", covariaten,
                                      " + (1 | patient_id)"))
  fit_combi <- draai_lmm(data_combi, f_combi_vol, f_combi_simpel)
  if (!is.null(fit_combi$model)) {
    co <- broom.mixed::tidy(fit_combi$model, effects="fixed", conf.int=TRUE) %>%
      filter(grepl("^tijd_jaren_bl:", term)) %>%
      mutate(predictor=sub("^tijd_jaren_bl:", "", term))
    if (nrow(co)>0) log_residu_resultaten[[paste("combi", uitkomst_log)]] <-
        co %>% transmute(uitkomst=uitkomst_log, predictor=predictor, type="Combinatie",
                         estimate, conf.low, conf.high, p.value,
                         n_patienten=n_model_patienten(fit_combi$model),
                         n_observaties=nobs(fit_combi$model), model_type="LMM op log-uitkomst")
  }
}
log_residu_tabel <- bind_rows(log_residu_resultaten)
write_xlsx(log_residu_tabel, "sensitiviteit_LMM_loguitkomsten_HPT_T25FWT.xlsx")
if (nrow(log_residu_tabel)>0) {
  log_plotdata <- log_residu_tabel %>%
    mutate(predictor_label=unname(label_predictor[predictor]),
           uitkomst_label=unname(label_uitkomst[uitkomst]))
  p_log_lmm <- ggplot(log_plotdata, aes(x=estimate, y=predictor_label, color=type)) +
    geom_vline(xintercept=0, linetype="dashed", color="grey40") +
    geom_point(position=position_dodge(width=.55)) +
    geom_errorbar(aes(xmin=conf.low, xmax=conf.high),
                  position=position_dodge(width=.55), width=.2) +
    facet_wrap(~uitkomst_label, scales="free_y") +
    labs(title="Predictor-tijd-effecten in LMM's met log-uitkomst",
         x="Effect op log-uitkomst per jaar (95% BI)", y=NULL, color="Model") +
    theme_minimal()
  ggsave("forestplot_loguitkomst_sensitiviteit.png", p_log_lmm,
         width=12, height=8, dpi=300)
}

# Geïntegreerde robuustheidsweergave voor de oorspronkelijke uitkomstschaal.
# De log-uitkomst staat in een aparte facet omdat de effecteenheid anders is.
bestand_primaire_resultaten <- "resultaten_alle_modellen.rds"
if (file.exists(bestand_primaire_resultaten)) {
  primair_rob <- readRDS(bestand_primaire_resultaten) %>%
    filter(!gefaald, is.finite(estimate)) %>%
    transmute(uitkomst,predictor,estimate,conf.low,conf.high,n_patienten,n_observaties,
              variant="Primair (Deel 2)",model_schaal="Oorspronkelijke uitkomstschaal")
  maak_robustheidsrijen <- function(d, label, schaal="Oorspronkelijke uitkomstschaal") {
    if (is.null(d) || !nrow(d)) return(tibble())
    d %>% filter(is.finite(estimate)) %>%
      transmute(uitkomst,predictor,estimate,conf.low,conf.high,n_patienten,n_observaties,
                variant=label,model_schaal=schaal)
  }
  robuustheid_origineel <- bind_rows(
    primair_rob,
    maak_robustheidsrijen(fu2_uitgesloten_tabel,"Zonder FU2"),
    maak_robustheidsrijen(versterkt_tabel,"Uitkomst op BL, FU1 en FU2"),
    maak_robustheidsrijen(verzwakt_tabel,"Uitkomst alleen op baseline"),
    maak_robustheidsrijen(strikt_tabel,"Strikte complete cases")
  )
  robuustheid_log <- if (nrow(log_residu_tabel)>0) {
    maak_robustheidsrijen(log_residu_tabel %>% filter(type=="Specifiek"),
                          "Log-uitkomst", "Log-uitkomstschaal")
  } else tibble()
  robuustheid_tabel <- bind_rows(robuustheid_origineel,robuustheid_log) %>%
    mutate(predictor_label=unname(label_predictor[predictor]),
           uitkomst_label=unname(label_uitkomst[uitkomst]))
  write_xlsx(list("Alle varianten"=robuustheid_tabel),
             "geintegreerde_robustheidsvergelijking.xlsx")
  if (nrow(robuustheid_tabel)>0) {
    robuustheid_tabel <- robuustheid_tabel %>%
      mutate(panel_label=paste(model_schaal,uitkomst_label,sep=" — "))
    p_robuustheid <- ggplot(robuustheid_tabel,
                            aes(x=estimate,y=predictor_label,color=variant,group=variant)) +
      geom_vline(xintercept=0,linetype="dashed",color="grey45") +
      geom_point(position=position_dodge(width=.65),size=1.8) +
      geom_errorbar(aes(xmin=conf.low,xmax=conf.high),
                    position=position_dodge(width=.65),width=.16) +
      facet_wrap(~panel_label,scales="free",ncol=3) +
      labs(title="Robuustheid van predictor-tijd-effecten over sensitiviteitsmodellen",
           x="Effect per jaar (95% BI; oorspronkelijke of log-schaal per paneel)",y=NULL,color="Modelvariant") +
      theme_minimal(base_size=9) + theme(legend.position="bottom")
    ggsave("geintegreerde_robustheidsvergelijking.png",p_robuustheid,
           width=15,height=10,dpi=300)
  }
} else {
  warning("Primaire resultaten uit Deel 2 ontbreken; voer Deel 2 uit vóór de robuustheidsvergelijking in Deel 3.")
}

#---------------------------------------------------------------------
# 22. Combinatiemodel: QQ-vergelijking normale versus log-uitkomsten ####
# De log1p(EDSS)-modellen zijn uitsluitend diagnostisch bedoeld om QQ-plots
# naast elkaar te bekijken; interpreteer ze niet als primaire EDSS-modellen.

# Zes combinatiemodellen volgens de Deel 2-specificatie: alle acht predictoren,
# complete baselinepredictoren en uitkomst op baseline, plus een uitkomstmeting
# op FU1. Voor HPT9/T25FWT moeten tijden positief zijn om te kunnen loggen; die
# voorwaarde geldt voor beide modellen van het paar.
combi_qq_sens_resultaten <- list()
combi_qq_sens_modellen <- list()
combi_qq_sens_residuen <- list()

for (outcome in uitkomsten) {
  geldig_bl <- ms_data_compleet %>% filter(TimePoint==1,
                                           if_all(all_of(predictoren), ~ !is.na(.)),
                                           !is.na(.data[[outcome]]),
                                           if (outcome %in% c("HPT9","T25FWT")) .data[[outcome]] > 0 else .data[[outcome]] >= 0) %>%
    pull(patient_id) %>% unique()
  geldig_fu1 <- ms_data_compleet %>% filter(TimePoint==2,
                                            !is.na(.data[[outcome]]),
                                            if (outcome %in% c("HPT9","T25FWT")) .data[[outcome]] > 0 else .data[[outcome]] >= 0) %>%
    pull(patient_id) %>% unique()
  ids_sens <- intersect(geldig_bl,geldig_fu1)
  data_sens <- ms_data_compleet %>%
    filter(patient_id %in% ids_sens,!is.na(.data[[outcome]]),
           if (outcome %in% c("HPT9","T25FWT")) .data[[outcome]] > 0 else .data[[outcome]] >= 0)
  
  transformatie <- if (outcome=="edss") "log1p" else "log"
  log_naam <- if (outcome=="edss") "log1p_edss" else paste0("log_",outcome)
  data_sens[[log_naam]] <- if (transformatie=="log1p") log1p(data_sens[[outcome]]) else log(data_sens[[outcome]])
  
  formule_basis <- paste0("tijd_jaren_bl * (",paste(predictoren,collapse=" + "),") + ",
                          covariaten," + (1 + tijd_jaren_bl | patient_id)")
  formule_basis_simpel <- paste0("tijd_jaren_bl * (",paste(predictoren,collapse=" + "),") + ",
                                 covariaten," + (1 | patient_id)")
  formule_normaal <- as.formula(paste0(outcome," ~ ",formule_basis))
  formule_log <- as.formula(paste0(log_naam," ~ ",formule_basis))
  formule_normaal_simpel <- as.formula(paste0(outcome," ~ ",formule_basis_simpel))
  formule_log_simpel <- as.formula(paste0(log_naam," ~ ",formule_basis_simpel))
  fit_normaal <- draai_lmm(data_sens,formule_normaal,formule_normaal_simpel)
  fit_log <- draai_lmm(data_sens,formule_log,formule_log_simpel)
  
  for (schaal in c("normaal","log")) {
    fit <- if (schaal=="normaal") fit_normaal else fit_log
    if (is.null(fit$model)) next
    key <- paste(outcome,schaal,sep="_")
    combi_qq_sens_modellen[[key]] <- fit$model
    rstd <- as.numeric(scale(resid(fit$model)))
    combi_qq_sens_residuen[[key]] <- tibble(
      uitkomst=outcome, schaal=schaal, residu_standaard=rstd)
    qq_bestand <- paste0("qq_sens_combi_",outcome,"_",schaal,".png")
    p_qq_ind <- ggplot(tibble(residu_standaard=rstd),aes(sample=residu_standaard)) +
      stat_qq() + stat_qq_line(color="#B2182B") +
      labs(title=paste("QQ-plot van residuen:",unname(label_uitkomst[outcome]),
                       if (schaal=="normaal") "originele uitkomst" else paste(transformatie,"uitkomst"),"combinatie-LMM"),
           x="Theoretische kwantielen",y="Gestandaardiseerde residuen") + theme_minimal()
    ggsave(qq_bestand,p_qq_ind,width=5.5,height=4.5,dpi=300)
    combi_qq_sens_resultaten[[key]] <- tibble(
      uitkomst=outcome,schaal=if (schaal=="normaal") "Originele schaal" else if (outcome=="edss") "log1p (alleen diagnostisch)" else transformatie,
      n_patienten=n_model_patienten(fit$model),n_observaties=nobs(fit$model),
      model_type=fit$model_type,qq_bestand=qq_bestand,
      inclusie="Deel 2-combi-inclusie; HPT9/T25FWT > 0 vereist en dezelfde subset binnen elk paar")
  }
}

combi_qq_sens_tabel <- bind_rows(combi_qq_sens_resultaten)
write_xlsx(combi_qq_sens_tabel,"sensitiviteit_combi_QQ_normaal_vs_log.xlsx")
combi_qq_sens_qqdata <- bind_rows(combi_qq_sens_residuen) %>%
  mutate(uitkomst_label=unname(label_uitkomst[uitkomst]),
         schaal=factor(schaal,levels=c("normaal","log"),
                       labels=c("Originele uitkomst","Log-uitkomst")))
if (nrow(combi_qq_sens_qqdata)>0) {
  p_qq_vergelijking <- ggplot(combi_qq_sens_qqdata,aes(sample=residu_standaard)) +
    stat_qq(size=.75,alpha=.7) + stat_qq_line(color="#B2182B",linewidth=.6) +
    facet_grid(schaal~uitkomst_label) +
    labs(title="QQ-plots van combinatiemodellen: originele versus log-uitkomst",
         x="Theoretische kwantielen",y="Gestandaardiseerde residuen") +
    theme_minimal(base_size=10)
  ggsave("qq_vergelijking_combi_alle_uitkomsten_normaal_vs_log.png",
         p_qq_vergelijking,width=12,height=8,dpi=300)
}
#---------------------------------------------------------------------
# 23. Uitvoer ####

# Per analyse de uiteindelijke aantallen en inclusiebasis bundelen.
n_tabelobjecten_deel3 <- c(
  "progressie_componenten","progressie_aantallen_tabel","delta_tabel","delta_lineair_tabel",
  "nietlineair_tabel",
  "subtype_tabel","dmt_tabel","random_effects_tabel",
  "covar_tabel","groephelling_tabel","groephelling_paar_tabel","fu2_uitgesloten_tabel",
  "raw_lmm_tabel","replicatie_groep_tabel",
  "versterkt_tabel","verzwakt_tabel","baseline_overlap_tabel",
  "missingness_cat","missingness_cont","groepstoetsen_tabel","baseline_progressie_tabel",
  "subset_cont_test_tabel","subset_cont_samenvatting_tabel","subset_cat_tests","subset_cat_samenvatting",
  "anova_predictor_tabel","tukey_predictor_tabel","maxn_specifiek_tabel","combinatie_aic_tabel",
  "cv_model_tabel","delta_cv_tabel",
  "aic_kandidaten_per_uitkomst","beste_interactie_tabel","strikt_tabel",
  "log_residu_tabel","combi_qq_sens_tabel","delta_specifiek_tabel",
  "delta_combi_tabel","delta_combi_top10","gezamenlijke_aic_tabel"
)
beschrijf_selectie_deel3 <- function(objectnaam) {
  dplyr::case_when(
    grepl("missingness",objectnaam) ~ "Eén baseline-record per patiënt; groepen op basis van ten minste één uitkomst beschikbaar op FU1 of FU2.",
    grepl("progressie|baseline_progressie|anova_predictor|groepstoets",objectnaam) ~ "Alle drie progressiekenmerken bepaald met beschikbare BL- en FU2-metingen; baselinevergelijkingen gebruiken patiënten met bekende progressiegroep en niet-missende betreffende variabele.",
    grepl("delta",objectnaam,ignore.case=TRUE) ~ "Paarsgewijs beschikbare meetwaarden op de in de tabel/sectie genoemde bezoeken; jaarlijkse delta gebruikt het werkelijke tijdsinterval.",
    grepl("maxn",objectnaam) ~ "Predictor-specifieke beschikbare deelnemers; BL- en FU1-uitkomst vereist, modelrijen compleet voor betreffende predictor en covariaten.",
    grepl("aic|combinatie",objectnaam,ignore.case=TRUE) ~ "Per uitkomst complete cases voor de predictoren in het kandidaatmodel, covariaten, tijd en uitkomst; LMM-N na fit.",
    grepl("strikt",objectnaam) ~ "Strikte complete-case selectie: alle predictoren op baseline en alle uitkomsten op BL, FU1 en FU2.",
    grepl("log|qq",objectnaam,ignore.case=TRUE) ~ "Sensitiviteitsgroep zoals in de betreffende sectie; alleen positieve waarden waar log-transformatie dat vereist; complete modelrijen.",
    TRUE ~ "Selectie zoals beschreven in de betreffende analyse; bij modellen zijn n_patienten en n_observaties afkomstig uit het gefitte model."
  )
}
maak_N_regels_deel3 <- function(objectnaam) {
  if (!exists(objectnaam,envir=.GlobalEnv,inherits=FALSE)) return(tibble())
  x <- get(objectnaam,envir=.GlobalEnv,inherits=FALSE)
  if (!is.data.frame(x) || !nrow(x)) return(tibble())
  patkol <- intersect(c("n_patienten","n_beoordeelbaar","N_groep","N","n"),names(x))
  obskol <- intersect(c("n_observaties","n_obs","n_rijen","n_voorspellingen"),names(x))
  if (!length(patkol) && !length(obskol)) return(tibble())
  detailkol <- intersect(c("uitkomst","predictor","predictoren","predictoren_label","term",
                           "model_type","groep","progressie_groep","followup_aanwezig","Variabele","variabele",
                           "random_effects_structuur","convergent","singulier","convergentie_melding",
                           "label","niveau","n_subset","n_buiten_subset"),names(x))
  detail <- if (length(detailkol)) apply(x[,detailkol,drop=FALSE],1,function(z)
    paste(paste0(detailkol,"=",z),collapse="; ")) else rep("",nrow(x))
  n_pat <- if (length(patkol)) suppressWarnings(as.integer(x[[patkol[1]]])) else rep(NA_integer_,nrow(x))
  n_obs <- if (length(obskol)) suppressWarnings(as.integer(x[[obskol[1]]])) else
    if (length(patkol)) n_pat else rep(NA_integer_,nrow(x))
  selectie_uit_tabel <- if ("selectie" %in% names(x)) as.character(x$selectie) else
    rep(beschrijf_selectie_deel3(objectnaam),nrow(x))
  get_text <- function(nm) if(nm %in% names(x)) as.character(x[[nm]]) else rep(NA_character_,nrow(x))
  get_flag <- function(nm) if(nm %in% names(x)) as.logical(x[[nm]]) else rep(NA,nrow(x))
  tibble(analyse=objectnaam,detail=detail,n_patienten=n_pat,n_observaties=n_obs,
         model_type=get_text("model_type"),
         random_effects_structuur=get_text("random_effects_structuur"),
         convergent=get_flag("convergent"),singulier=get_flag("singulier"),
         convergentie_melding=get_text("convergentie_melding"),
         selectie=selectie_uit_tabel)
}
n_per_analyse_deel3 <- bind_rows(
  bind_rows(analyse_N_deel3_lmm),
  purrr::map_dfr(n_tabelobjecten_deel3,maak_N_regels_deel3)
) %>% distinct() %>% arrange(analyse,detail)
if (!nrow(n_per_analyse_deel3)) n_per_analyse_deel3 <- tibble(
  analyse="Geen N-resultaten beschikbaar",detail="",n_patienten=NA_integer_,
  n_observaties=NA_integer_,selectie="Voer Deel 3 uit om de N-audit te vullen.")
write_xlsx(n_per_analyse_deel3,"N_per_analyse_deel3.xlsx")



cat("\n\nDEEL 3 AANVULLENDE ANALYSES VOLTOOID.\n")
cat("Excel:", file.path(projectmap, "excel", "deel 3"),
    "| CSV:", file.path(projectmap, "csv", "deel 3"),
    "| Figuren:", file.path(projectmap, "figuren"), "\n")

#---------------------------------------------------------------------
# EINDE ####
