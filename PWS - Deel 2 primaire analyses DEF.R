## Deel 2: Data analyses
#
# 1. Librarys en data inladen
# 2. filter functie voor LMM
# 3. Specifieke LMMs
# 4. Sensitiviteisanalyse
# 5. Combinatie LMMs
# 6. Spearman heatmap
# 7. Forestplot interactieterm en intercept
# 8. Modelvergelijking AIC/BIC
# 9. Trajectplot
# 10. Aantallen overzicht en wegschrijven

#---------------------------------------------------------------------

# 1. Librarys en data inladen ####
library(dplyr)
library(tidyr)
library(lme4)
library(lmerTest)
library(ggplot2)
library(broom.mixed) 
library(performance) 
library(ggeffects)
library(writexl)



# Inladen data uit deel 1 en het aanmaken van uitvoermappen 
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
uitvoermappen <- c("figuren/QQ plots/deel 2", "figuren/Forestplots/deel 2",
                   "figuren/Heatmaps/deel 2", "figuren/Overige figuren/deel 2",
                   "excel/deel 2", "csv/deel 2", "logs/deel 2")
for (d in uitvoermappen) dir.create(d, recursive=TRUE, showWarnings=FALSE)
cat("Uitvoerbasis Deel 2:", projectmap, "\n")
cat("Excel:", file.path(projectmap, "excel", "deel 2"),
    "| CSV:", file.path(projectmap, "csv", "deel 2"),
    "| Figuren:", file.path(projectmap, "figuren"), "\n")
write_xlsx <- function(x, path, ...) {
  stem <- tools::file_path_sans_ext(basename(path))
  if (is.data.frame(x) && ncol(x)==0) x <- tibble::tibble(Status="Geen resultaten beschikbaar")
  writexl::write_xlsx(x, file.path("excel", "deel 2", paste0(stem, ".xlsx")), ...)
  if (is.list(x) && !is.data.frame(x)) {
    noms <- names(x); if (is.null(noms)) noms <- paste0("feuille", seq_along(x))
    for (i in seq_along(x)) {
      tabnaam <- gsub("[^[:alnum:]_-]+", "_", noms[i])
      tab <- x[[i]]; if (is.data.frame(tab) && ncol(tab)==0) tab <- tibble::tibble(Status="Geen resultaten beschikbaar")
      utils::write.csv2(tab, file.path("csv", "deel 2", paste0(stem, "__", tabnaam, ".csv")), row.names=FALSE, na="")
    }
  } else utils::write.csv2(x, file.path("csv", "deel 2", paste0(stem, ".csv")), row.names=FALSE, na="")
}
ggsave <- function(filename, plot=ggplot2::last_plot(), ..., path=NULL,
                   device=NULL, scale=1, width=NULL, height=NULL, units="in",
                   dpi=300, limitsize=TRUE, bg=NULL) {
  nm <- basename(filename)
  map <- if (grepl("qq", nm, ignore.case=TRUE)) "QQ plots" else if (grepl("forest", nm, ignore.case=TRUE)) "Forestplots" else if (grepl("heatmap|baselinekenmerken_", nm, ignore.case=TRUE)) "Heatmaps" else "Overige figuren"
  doel <- file.path("figuren", map, "deel 2"); dir.create(doel, recursive=TRUE, showWarnings=FALSE)
  ggplot2::ggsave(filename=nm, plot=plot, ..., path=doel, device=device,
                  scale=scale, width=width, height=height, units=units,
                  dpi=dpi, limitsize=limitsize, bg=bg)
}

ms_data_compleet <- readRDS("ms_data_voor_analyse.rds")
if (!all(c("mstype_bl", "therapyline_bl", "gender_bl") %in% names(ms_data_compleet))) {
  stop("Baselinecovariaten ontbreken. Draai eerst de bijgewerkte Deel 1.")
}
if (!"hoofdsubset_deel2" %in% names(ms_data_compleet)) {
  stop("De hoofdsubset ontbreekt. Draai eerst de bijgewerkte Deel 1.")
}

predictoren <- c("NFL_std", "GFAP_std", "nMUCCA_std", "nLesionVol_std",
                 "nTBV_std", "nDGMV_std", "Cortex_thickness_std", "Brain_PAD_std")

label_predictor <- c(
  NFL_std = "sNfL", GFAP_std = "sGFAP", nMUCCA_std = "nMUCCA",
  nLesionVol_std = "nLV", nTBV_std = "nTBV", nDGMV_std = "nDGMV",
  Cortex_thickness_std = "Corticale dikte", Brain_PAD_std = "Brain-PAD")

uitkomsten <- c("edss", "HPT9", "T25FWT")
label_uitkomst <- c(edss="EDSS",HPT9="9HPT",T25FWT="T25FWT")

# Functie voor QQ-plot van de residuen per LMM

maak_residu_qq <- function(model, bestandsnaam, titel) {
  if (is.null(model)) return(invisible(NULL))
  d <- data.frame(residu = resid(model), voorspeld = fitted(model))
  p <- ggplot(d, aes(sample = residu)) + stat_qq() + stat_qq_line(color = "#B2182B") +
    labs(title = paste("QQ-plot van de residuen:", titel), x = "Theoretische kwantielen", y = "Residuen") + theme_minimal(base_size = 12)
  ggsave(bestandsnaam, p, width = 6, height = 5, dpi = 300)
  p_fit <- ggplot(d, aes(x=voorspeld, y=residu)) +
    geom_point(alpha=.45, color="#22577A") + geom_hline(yintercept=0, linetype="dashed") +
    geom_smooth(method="loess", se=FALSE, color="#B2182B", linewidth=.8) +
    labs(title=paste("Residuen versus voorspelde waarden:", titel),
         x="Voorspelde waarde", y="Residuen") + theme_minimal(base_size=12)
  ggsave(sub("^qq_", "residu_fitted_", bestandsnaam), p_fit, width=6, height=5, dpi=300)
}

#---------------------------------------------------------------------

# 2. filter functie voor LMM ####

# Hierin wordt een filter aangemaakt voor zowel de primaire analyse als de sensitiviteitsanalyse.
# Primaire analyse (vereis_fu1 = TRUE), selecteert de in deel 1 vastgelegde primaire
# patientengroep (alle drie uitkomsten op BL en FU1, alle acht predictoren en
# covariaten op BL). Alle specifieke LMM en het combimodel starten zo met dezelfde
# patienten. de functie gebruikt per model de rijen waarop de uitkomst en alle termen in
# dat model beschikbaar zijn.
#
# Sensitiviteitsanalyse (vereis_fu1 = FALSE), dezelfde opzet, maar zonder FU1-eis.
# Alleen BL is verplicht, alle acht predictoren, alle drie uitkomsten en de
# baselinecovariaten moeten op BL compleet zijn. Ook deze groep is voor elk model gelijk.

covariaten_model <- c("leeftijd_onset_bl_c", "leeftijd_bl_c", "mstype_bl",
                      "therapyline_bl", "gender_bl")

ids_sensitiviteitssubset <- function(data) {
  bl <- data[which(!is.na(data$TimePoint) & data$TimePoint == 1), , drop = FALSE]
  vereist <- c(predictoren, uitkomsten, covariaten_model)
  compleet <- stats::complete.cases(bl[, vereist, drop = FALSE])
  unique(bl$patient_id[compleet])
}

filter_voor_model <- function(data, predictor_col, uitkomst_col, vereis_fu1 = TRUE) {
  if (vereis_fu1) {
    ids_subset <- unique(data$patient_id[
      !is.na(data$hoofdsubset_deel2) & data$hoofdsubset_deel2
    ])
  } else {
    ids_subset <- ids_sensitiviteitssubset(data)
  }
  model_idx <- which(data$patient_id %in% ids_subset &
                       !is.na(data[[uitkomst_col]]) & !is.na(data$tijd_jaren_bl))
  data[model_idx, , drop=FALSE]
}
#---------------------------------------------------------------------

# 3. Specifieke LMMs op gelijke subset per uitkomst ####

# functie om het LMM te laten draaien
draai_model <- function(data, predictor_col, uitkomst_col, vereis_fu1 = TRUE) {
  
  data_model  <- filter_voor_model(data, predictor_col, uitkomst_col, vereis_fu1)
  
  # volledige model
  
  formule_vol <- as.formula(paste0(
    uitkomst_col, " ~ tijd_jaren_bl * ", predictor_col,
    " + leeftijd_onset_bl_c + leeftijd_bl_c + mstype_bl + therapyline_bl + gender_bl",
    " + (1 + tijd_jaren_bl | patient_id)"))
  
  model_specifiek <- tryCatch(lmer(formule_vol, data = data_model, 
                                   REML = TRUE), error = function(e) NULL)
  model_type <- "volledig (random intercept + slope)"
  
  # Terugval simpel model bij problemen
  
  if (is.null(model_specifiek) || isSingular(model_specifiek) || 
      !all(unlist(check_convergence(model_specifiek)))) {
    formule_simpel <- as.formula(paste0(
      uitkomst_col, " ~ tijd_jaren_bl * ", predictor_col,
      " + leeftijd_onset_bl_c + leeftijd_bl_c + mstype_bl + therapyline_bl + gender_bl",
      " + (1 | patient_id)"))
    model_specifiek <- tryCatch(lmer(formule_simpel, data = data_model, 
                                     REML = TRUE), error = function(e) NULL)
    model_type <- "versimpeld (alleen random intercept)"
    if (is.null(model_specifiek)) model_type <- "mislukt"
  }
  
  list(model = model_specifiek,
       n_patienten = if (is.null(model_specifiek)) NA_integer_ else as.integer(lme4::ngrps(model_specifiek)[1]),
       n_observaties = if (is.null(model_specifiek)) NA_integer_ else stats::nobs(model_specifiek),
       model_type = model_type)}

# uitvoeren model en ophalen van resultaten.

resultaten_lijst <- list()
intercept_resultaten_lijst <- list()
sample_size_lijst <- list()
alle_summaries <- list()

for (uitkomst in uitkomsten) {
  for (predictor in predictoren) {
    
    cat("\n- Model:", uitkomst, "~", predictor, "-\n")
    uitslag <- draai_model(ms_data_compleet, predictor, uitkomst, 
                           vereis_fu1 = TRUE)
    
    sample_size_lijst[[paste(uitkomst, predictor)]] <- data.frame(
      uitkomst = uitkomst, predictor = predictor,
      n_patienten = uitslag$n_patienten, n_observaties = uitslag$n_observaties )
    
    if (is.null(uitslag$model)) {
      resultaten_lijst[[paste(uitkomst, predictor)]] <- data.frame(
        uitkomst = uitkomst, predictor = predictor, estimate = NA,
        conf.low = NA, conf.high = NA, p.value = NA, gefaald = TRUE,
        model_type = uitslag$model_type, AIC = NA_real_, BIC = NA_real_,
        R2_marginaal=NA_real_,R2_conditioneel=NA_real_,
        n_patienten=NA_integer_, n_observaties=NA_integer_ )
      next }
    
    r2_specifiek <- tryCatch(performance::r2_nakagawa(uitslag$model),error=function(e) NULL)
    r2_marginaal <- if (is.null(r2_specifiek)) NA_real_ else as.numeric(r2_specifiek$R2_marginal)
    r2_conditioneel <- if (is.null(r2_specifiek)) NA_real_ else as.numeric(r2_specifiek$R2_conditional)
    
    
    maak_residu_qq(uitslag$model, paste0("qq_lmm_", uitkomst, "_", predictor, ".png"),
                   paste(label_uitkomst[uitkomst], label_predictor[predictor], "(specifiek LMM)"))
    intercept_co <- tidy(uitslag$model, effects = "fixed", conf.int = TRUE) %>% filter(term == "(Intercept)")
    if (nrow(intercept_co) == 1) intercept_resultaten_lijst[[paste(uitkomst, predictor)]] <- intercept_co %>%
      transmute(uitkomst = uitkomst, predictor = predictor, estimate, conf.low, conf.high)
    volledige_summary <- capture.output({
      cat("\n\n=================================================\n")
      cat("MODEL:", uitkomst, "~", predictor, "\n")
      cat("=================================================\n")
      print(summary(uitslag$model))})
    cat(paste(volledige_summary, collapse = "\n"), "\n")   
    alle_summaries[[paste(uitkomst, predictor)]] <- volledige_summary
    
    coefs <- tidy(uitslag$model, effects = "fixed", conf.int = TRUE)
    rij <- coefs %>% filter(grepl(paste0("^tijd_jaren_bl:", predictor), term))
    
    if (nrow(rij) != 1) {
      warning("Interactieterm niet schatbaar of ontbreekt: ", uitkomst, " ~ ", predictor)
      aic_model <- AIC(update(uitslag$model, REML=FALSE))
      bic_model <- BIC(update(uitslag$model, REML=FALSE))
      resultaten_lijst[[paste(uitkomst, predictor)]] <- data.frame(
        uitkomst=uitkomst, predictor=predictor, estimate=NA_real_,
        conf.low=NA_real_, conf.high=NA_real_, p.value=NA_real_, gefaald=TRUE,
        model_type=uitslag$model_type, AIC=aic_model, BIC=bic_model,
        R2_marginaal=r2_marginaal,R2_conditioneel=r2_conditioneel,
        n_patienten=uitslag$n_patienten, n_observaties=uitslag$n_observaties)
      next
    }
    
    resultaten_lijst[[paste(uitkomst, predictor)]] <- data.frame(
      uitkomst = uitkomst, predictor = predictor,
      estimate = rij$estimate, conf.low = rij$conf.low, conf.high = rij$conf.high,
      p.value = rij$p.value, gefaald = FALSE, model_type = uitslag$model_type, AIC = AIC(update(uitslag$model, REML = FALSE)), BIC = BIC(update(uitslag$model, REML = FALSE)),
      R2_marginaal=r2_marginaal,R2_conditioneel=r2_conditioneel,
      n_patienten=uitslag$n_patienten, n_observaties=uitslag$n_observaties )}}

# Wegschrijven van de resultaten

writeLines(unlist(alle_summaries), "alle_model_summaries.txt")

resultaten_tabel <- bind_rows(resultaten_lijst)
resultaten_tabel$p_adjusted <- p.adjust(resultaten_tabel$p.value, method = "BH")
sample_sizes <- bind_rows(sample_size_lijst)

write_xlsx(resultaten_tabel, "resultaten_alle_modellen.xlsx")
write_xlsx(sample_sizes, "steekproefgroottes_per_model.xlsx")
saveRDS(resultaten_tabel, "resultaten_alle_modellen.rds")
print(resultaten_tabel)
print(sample_sizes)

#---------------------------------------------------------------------

# 4. Sensitiviteitsanalyse specifieke LMMs zonder FU1-eis ####
# Dezelfde modellen als in sectie 3, maar op de BL-subset, alleen BL is verplicht.
# Alleen de combinaties met BH-gecorrigeerde p < 0,05 in de hoofdanalyse worden herhaald.

ids_hoofd <- unique(ms_data_compleet$patient_id[
  !is.na(ms_data_compleet$hoofdsubset_deel2) & ms_data_compleet$hoofdsubset_deel2])
ids_sens  <- ids_sensitiviteitssubset(ms_data_compleet)
cat("\nPatienten primaire subset (alle uitkomstmaten op BL en FU1):", length(ids_hoofd),
    "| patienten sensitiviteitssubset (alleen BL):", length(ids_sens), "\n")
if (length(setdiff(ids_hoofd, ids_sens)) > 0) {
  warning(length(setdiff(ids_hoofd, ids_sens)),
          " patienten uit de hoofdsubset zitten niet in de sensitiviteitssubset; controleer Deel 1.")
}

significante_combinaties <- resultaten_tabel %>% filter(p_adjusted < 0.05, !gefaald)
sensitiviteit_summaries <- list()
sensitiviteit_lijst <- list()

for (i in seq_len(nrow(significante_combinaties))) {
  uitkomst  <- significante_combinaties$uitkomst[i]
  predictor <- significante_combinaties$predictor[i]
  
  # model uitvoeren zonder FU1 verplichting
  
  uitslag <- draai_model(ms_data_compleet, predictor, uitkomst, vereis_fu1 = FALSE)
  if (is.null(uitslag$model)) next
  maak_residu_qq(uitslag$model, paste0("qq_sens_lmm_", uitkomst, "_", predictor, ".png"),
                 paste(label_uitkomst[uitkomst], label_predictor[predictor],
                       "(sensitiviteit, specifiek LMM)"))
  
  # resultaten verzamelen en netjes opslaan
  
  sensitiviteit_summaries[[paste(uitkomst, predictor)]] <- capture.output({
    cat("\n\n=================================================\n")
    cat("SENSITIVITEITSANALYSE (geen FU1-eis):", uitkomst, "~", predictor, "\n")
    cat("=================================================\n")
    print(summary(uitslag$model))})
  
  coefs <- tidy(uitslag$model, effects = "fixed", conf.int = TRUE)
  rij <- coefs %>% filter(grepl(paste0("^tijd_jaren_bl:", predictor), term))
  
  if (nrow(rij) == 1) {
    r2_sens <- tryCatch(performance::r2_nakagawa(uitslag$model),error=function(e) NULL)
    sensitiviteit_lijst[[paste(uitkomst, predictor)]] <- tibble(
      uitkomst = as.character(uitkomst),
      predictor = as.character(predictor),
      estimate_sensitiviteit = rij$estimate,
      conf.low_sensitiviteit = rij$conf.low,
      conf.high_sensitiviteit = rij$conf.high,
      p_sensitiviteit = rij$p.value,
      n_patienten_sensitiviteit = uitslag$n_patienten,
      n_observaties_sensitiviteit = uitslag$n_observaties,
      R2_marginaal_sensitiviteit=if(is.null(r2_sens)) NA_real_ else as.numeric(r2_sens$R2_marginal),
      R2_conditioneel_sensitiviteit=if(is.null(r2_sens)) NA_real_ else as.numeric(r2_sens$R2_conditional),
      model_type_sensitiviteit = uitslag$model_type
    )
  }
}

if (length(sensitiviteit_summaries) > 0) {
  writeLines(unlist(sensitiviteit_summaries), "sensitiviteit_model_summaries.txt")
}
sensitiviteit_tabel <- bind_rows(sensitiviteit_lijst)

# Hoofdanalyse en sensitiviteitsanalyse vergelijken
vergelijking_sensitiviteit <- tibble()
if (nrow(sensitiviteit_tabel) > 0) {
  vergelijking_sensitiviteit <- significante_combinaties %>%
    select(uitkomst, predictor, estimate_hoofd = estimate,
           conf.low_hoofd = conf.low, conf.high_hoofd = conf.high,
           p_hoofd = p_adjusted, n_patienten_hoofd = n_patienten) %>%
    left_join(sensitiviteit_tabel, by = c("uitkomst", "predictor"))
  
  print(vergelijking_sensitiviteit)
  write_xlsx(vergelijking_sensitiviteit, "sensitiviteitsanalyse.xlsx")
} else {
  message("Er waren geen significante combinaties om de sensitiviteitsanalyse op uit te voeren.")
}

#---------------------------------------------------------------------

# 5. Combinatie LMMs op dezelfde subset als specifieke LMMs ####

draai_combinatie_model <- function(data, uitkomst_col, predictoren, vereis_fu1 = TRUE) {
  
  data_combi <- filter_voor_model(data, predictoren[1], uitkomst_col, vereis_fu1)
  
  formule_combi <- as.formula(paste0(
    uitkomst_col, " ~ tijd_jaren_bl * (", paste(predictoren, collapse = " + "), ") + ",
    "leeftijd_onset_bl_c + leeftijd_bl_c + mstype_bl + therapyline_bl + gender_bl + ",
    "(1 + tijd_jaren_bl | patient_id)"
  ))
  
  model_combi <- tryCatch(lmer(formule_combi, data = data_combi, REML = TRUE), error = function(e) NULL)
  model_type <- "volledig (random intercept + slope)"
  if (!is.null(model_combi) && (isSingular(model_combi) || !all(unlist(check_convergence(model_combi))))) {
    formule_simpel <- as.formula(paste0(
      uitkomst_col, " ~ tijd_jaren_bl * (", paste(predictoren, collapse = " + "), ") + ",
      "leeftijd_onset_bl_c + leeftijd_bl_c + mstype_bl + therapyline_bl + gender_bl + (1 | patient_id)"
    ))
    model_combi <- tryCatch(lmer(formule_simpel, data = data_combi, REML = TRUE), error = function(e) NULL)
    model_type <- "versimpeld (alleen random intercept)"
    if (is.null(model_combi)) model_type <- "mislukt"
  }
  
  list(model = model_combi,
       n_patienten = if (is.null(model_combi)) NA_integer_ else as.integer(lme4::ngrps(model_combi)[1]),
       n_observaties = if (is.null(model_combi)) NA_integer_ else stats::nobs(model_combi),
       model_type = model_type)
}

# Hoofdanalyse met FU1 eis
combinatie_resultaten <- list()
combi_intercept_resultaten <- list()
combinatie_summaries <- list()

for (uitkomst in uitkomsten) {
  uitslag <- draai_combinatie_model(ms_data_compleet, uitkomst, predictoren, vereis_fu1 = TRUE)
  cat("\nCombinatiemodel", uitkomst, "- aantal patienten:", uitslag$n_patienten, "\n")
  
  if (is.null(uitslag$model)) next
  maak_residu_qq(uitslag$model, paste0("qq_combi_", uitkomst, ".png"),
                 paste(label_uitkomst[uitkomst], "(combinatie-LMM)"))
  
  # Wegschrijven resultaten
  
  combinatie_summaries[[uitkomst]] <- capture.output({
    cat("\n\n=================================================\n")
    cat("COMBINATIEMODEL:", uitkomst, "(alle 8 predictoren)\n")
    cat("=================================================\n")
    print(summary(uitslag$model))
  })
  cat(paste(combinatie_summaries[[uitkomst]], collapse = "\n"), "\n")
  
  coefs_all <- tidy(uitslag$model, effects = "fixed", conf.int = TRUE)
  int_co <- coefs_all %>% filter(term == "(Intercept)")
  if (nrow(int_co) == 1) combi_intercept_resultaten[[uitkomst]] <- int_co %>%
    transmute(uitkomst = uitkomst, estimate, conf.low, conf.high)
  coefs <- coefs_all %>% filter(grepl("^tijd_jaren_bl:", term))
  coefs$uitkomst <- uitkomst
  coefs$n_patienten <- uitslag$n_patienten
  coefs$n_observaties <- uitslag$n_observaties
  coefs$model_type <- uitslag$model_type
  coefs$AIC <- AIC(update(uitslag$model, REML = FALSE))
  coefs$BIC <- BIC(update(uitslag$model, REML = FALSE))
  r2_combi <- tryCatch(performance::r2_nakagawa(uitslag$model),error=function(e) NULL)
  coefs$R2_marginaal <- if (is.null(r2_combi)) NA_real_ else as.numeric(r2_combi$R2_marginal)
  coefs$R2_conditioneel <- if (is.null(r2_combi)) NA_real_ else as.numeric(r2_combi$R2_conditional)
  combinatie_resultaten[[uitkomst]] <- coefs
  
}
combinatie_tabel <- bind_rows(combinatie_resultaten)
combinatie_tabel$p_adjusted <- p.adjust(combinatie_tabel$p.value, method = "BH")
writeLines(unlist(combinatie_summaries), "combinatiemodel_summaries.txt")
print(combinatie_tabel)
write_xlsx(combinatie_tabel, "resultaten_combinatiemodel.xlsx")

# Collineariteit tussen baselinepredictoren zelf (zonder interactietermen).
vif_data <- ms_data_compleet %>% filter(TimePoint==1) %>%
  select(patient_id, all_of(predictoren)) %>% distinct(patient_id,.keep_all=TRUE) %>%
  filter(if_all(all_of(predictoren), ~ !is.na(.)))
vif_baseline_resultaten <- lapply(predictoren, function(doel) {
  overige <- setdiff(predictoren, doel)
  fit_vif <- tryCatch(stats::lm(reformulate(overige, response=doel), data=vif_data),
                      error=function(e) NULL)
  r2 <- if (is.null(fit_vif)) NA_real_ else summary(fit_vif)$r.squared
  tibble(predictor=doel, n_patienten=nrow(vif_data), R2_aux= r2,
         VIF=if (is.na(r2) || r2 >= 1) NA_real_ else 1/(1-r2))
})
vif_baseline_tabel <- bind_rows(vif_baseline_resultaten)
write_xlsx(vif_baseline_tabel, "VIF_baselinepredictoren.xlsx")


# Sensitiviteitsanalyse van het combinatiemodel (zonder FU1-eis, gelijke BL-subset)
# Alleen de predictor-tijdtermen met BH-gecorrigeerde p < 0,05 in de hoofdanalyse.

combi_significant <- combinatie_tabel %>% filter(p_adjusted < 0.05)
vergelijking_combi_sensitiviteit <- tibble()

if (nrow(combi_significant) > 0) {
  combi_sensitiviteit_resultaten <- list()
  for (uitkomst in unique(combi_significant$uitkomst)) {
    uitslag_sens <- draai_combinatie_model(ms_data_compleet, uitkomst, predictoren, vereis_fu1 = FALSE)
    if (is.null(uitslag_sens$model)) next
    maak_residu_qq(uitslag_sens$model, paste0("qq_sens_combi_", uitkomst, ".png"),
                   paste(label_uitkomst[uitkomst], "(sensitiviteit, combinatie-LMM)"))
    
    coefs_sens <- tidy(uitslag_sens$model, effects = "fixed", conf.int = TRUE) %>%
      filter(grepl("^tijd_jaren_bl:", term))
    coefs_sens$uitkomst <- uitkomst
    coefs_sens$n_patienten_sensitiviteit <- uitslag_sens$n_patienten
    coefs_sens$n_observaties_sensitiviteit <- uitslag_sens$n_observaties
    r2_sens_combi <- tryCatch(performance::r2_nakagawa(uitslag_sens$model),error=function(e) NULL)
    coefs_sens$R2_marginaal_sensitiviteit <- if(is.null(r2_sens_combi)) NA_real_ else as.numeric(r2_sens_combi$R2_marginal)
    coefs_sens$R2_conditioneel_sensitiviteit <- if(is.null(r2_sens_combi)) NA_real_ else as.numeric(r2_sens_combi$R2_conditional)
    combi_sensitiviteit_resultaten[[uitkomst]] <- coefs_sens}
  
  combi_sensitiviteit_tabel <- bind_rows(combi_sensitiviteit_resultaten) %>%
    select(uitkomst, term, estimate_sensitiviteit = estimate,
           conf.low_sensitiviteit = conf.low, conf.high_sensitiviteit = conf.high,
           p_sensitiviteit = p.value, n_patienten_sensitiviteit, n_observaties_sensitiviteit,
           R2_marginaal_sensitiviteit,R2_conditioneel_sensitiviteit)
  
  vergelijking_combi_sensitiviteit <- combi_significant %>%
    select(uitkomst, term, estimate_hoofd = estimate,
           conf.low_hoofd = conf.low, conf.high_hoofd = conf.high,
           p_hoofd = p_adjusted, n_patienten_hoofd = n_patienten) %>%
    left_join(combi_sensitiviteit_tabel, by = c("uitkomst", "term")) %>%
    mutate(predictor = sub("^tijd_jaren_bl:", "", term))
  
  # Wegschrijven resultaten
  
  print(vergelijking_combi_sensitiviteit)
  write_xlsx(vergelijking_combi_sensitiviteit, "sensitiviteitsanalyse_combinatiemodel.xlsx")
} else {
  cat("\nGeen significante predictoren in het combinatiemodel: sensitiviteitsanalyse overgeslagen.\n")}


#---------------------------------------------------------------------

# 6. Spearman heatmap ####
# Baselinecorrelaties onderling tussen predictoren en uitkomstmaten via Spearman methode.
# in verschillende versies, significantiesterren en grijze vakjes.

heatmap_variabelen <- c("edss", "HPT9", "T25FWT", "nLesionVol_std", "nTBV_std",
                        "nDGMV_std", "nMUCCA_std", "Cortex_thickness_std",
                        "Brain_PAD_std", "NFL_std", "GFAP_std")
baseline_voor_corr <- ms_data_compleet %>%
  filter(TimePoint == 1) %>%
  select(all_of(heatmap_variabelen))
corr_matrix <- cor(as.matrix(baseline_voor_corr), method="spearman",
                   use="pairwise.complete.obs")
p_matrix <- matrix(NA_real_, nrow=ncol(baseline_voor_corr), ncol=ncol(baseline_voor_corr),
                   dimnames=list(names(baseline_voor_corr), names(baseline_voor_corr)))
n_matrix <- p_matrix
for (i in seq_len(ncol(baseline_voor_corr))) {
  for (j in seq_len(ncol(baseline_voor_corr))) {
    if (i == j) next
    x <- baseline_voor_corr[[i]]; y <- baseline_voor_corr[[j]]
    ok <- stats::complete.cases(x, y)
    if (sum(ok) >= 3 && length(unique(x[ok])) > 1 && length(unique(y[ok])) > 1) {
      test_rho <- tryCatch(stats::cor.test(x[ok], y[ok], method="spearman", exact=FALSE),
                           error=function(e) NULL)
      if (!is.null(test_rho)) p_matrix[i,j] <- test_rho$p.value
      n_matrix[i,j] <- sum(ok)
    }
  }
}
upper_idx <- which(upper.tri(corr_matrix, diag=TRUE), arr.ind=TRUE)
corr_df <- data.frame(
  row_i=upper_idx[,"row"], col_j=upper_idx[,"col"],
  var_row=rownames(corr_matrix)[upper_idx[,"row"]],
  var_col=colnames(corr_matrix)[upper_idx[,"col"]],
  rho=corr_matrix[upper_idx], p_raw=p_matrix[upper_idx],
  n_pair=n_matrix[upper_idx]
)
off_diagonal <- corr_df$row_i != corr_df$col_j & !is.na(corr_df$p_raw)
corr_df$p_BH <- NA_real_
corr_df$p_BH[off_diagonal] <- p.adjust(corr_df$p_raw[off_diagonal], method="BH")
corr_df$significant <- corr_df$row_i == corr_df$col_j |
  (!is.na(corr_df$p_BH) & corr_df$p_BH < 0.05)
corr_df$ster <- ifelse(is.na(corr_df$p_BH), "",
                       ifelse(corr_df$p_BH < .001, "***",
                              ifelse(corr_df$p_BH < .01, "**",
                                     ifelse(corr_df$p_BH < .05, "*", ""))))
alle_labels <- c(label_predictor, label_uitkomst)
toon_label <- function(x) {
  x <- as.character(x)
  uit <- x
  aanwezig <- x %in% names(alle_labels)
  uit[aanwezig] <- unname(as.character(alle_labels[x[aanwezig]]))
  uit
}
corr_df$x <- corr_df$col_j
corr_df$y <- length(heatmap_variabelen) - corr_df$row_i + 1
corr_df$label_rho <- ifelse(is.na(corr_df$rho), "", formatC(corr_df$rho, format="f", digits=2))
corr_df$label_ster <- ifelse(corr_df$label_rho == "", "", paste0(corr_df$label_rho, corr_df$ster))
corr_df$fill_sig <- ifelse(corr_df$significant, corr_df$rho, NA_real_)
rijlabels <- data.frame(i=seq_along(heatmap_variabelen),
                        label=toon_label(heatmap_variabelen))
rijlabels$x <- rijlabels$i - 0.53
rijlabels$y <- length(heatmap_variabelen) - rijlabels$i + 1

maak_corr_plot <- function(variant=c("normaal", "sterren", "grijs")) {
  variant <- match.arg(variant)
  labelkolom <- if (variant == "sterren") "label_ster" else "label_rho"
  vulling <- if (variant == "grijs") "fill_sig" else "rho"
  figuurtitel <- switch(variant,
                        normaal="Spearman-correlaties bij baseline: uitkomstmaten en predictoren",
                        sterren="Spearman-correlaties bij baseline: uitkomstmaten en predictoren met significantiesterren",
                        grijs="Spearman-correlaties bij baseline: uitkomstmaten en predictoren, niet-significante vakken grijs")
  ggplot(corr_df, aes(x=x, y=y, fill=.data[[vulling]])) +
    geom_tile(color="white", linewidth=.35) +
    geom_text(aes(label=.data[[labelkolom]]), size=3.2) +
    geom_text(data=rijlabels, aes(x=x,y=y,label=label), inherit.aes=FALSE,
              angle=45, hjust=1, size=3.1, color="grey20") +
    scale_fill_gradient2(low="#2166AC", mid="white", high="#B2182B",
                         midpoint=0, limits=c(-1,1), name="Spearman ρ", na.value="grey82") +
    scale_x_continuous(position="top", breaks=seq_along(heatmap_variabelen),
                       labels=toon_label(heatmap_variabelen), limits=c(-1.1,length(heatmap_variabelen)+.5),
                       expand=c(0,0)) +
    scale_y_continuous(breaks=NULL, limits=c(.5,length(heatmap_variabelen)+.5), expand=c(0,0)) +
    coord_fixed(clip="off") +
    labs(title=figuurtitel, x=NULL, y=NULL) +
    theme_minimal(base_size=11) +
    theme(axis.text.x=element_text(size=9, angle=45, hjust=0, vjust=0),
          axis.text.y=element_blank(), axis.ticks=element_blank(),
          panel.grid=element_blank(), plot.margin=margin(12,18,12,12))
}
p_corr <- maak_corr_plot("normaal")
p_corr_sterren <- maak_corr_plot("sterren")
p_corr_grijs <- maak_corr_plot("grijs")
ggsave("heatmap_correlatie_BL_normaal.png", p_corr, width=11, height=9, dpi=300)
ggsave("heatmap_correlatie_BL_significantiesterren.png", p_corr_sterren, width=11, height=9, dpi=300)
ggsave("heatmap_correlatie_BL_niet_significant_grijs.png", p_corr_grijs, width=11, height=9, dpi=300)

#---------------------------------------------------------------------
# 7. Forestplots interactieterm en intercept ####
# Het maken van een Forestplot met de BI per predictor.
resultaten_tabel_plot <- resultaten_tabel %>%
  mutate(predictor_label = unname(label_predictor[predictor]),
         uitkomst_label = unname(label_uitkomst[uitkomst]))

ggplot(resultaten_tabel_plot, aes(x = estimate, y = predictor_label)) +
  geom_point(size = 2) +
  geom_errorbar(aes(xmin = conf.low, xmax = conf.high), width = 0.2) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  facet_wrap(~ uitkomst_label, scales = "free_x") +
  scale_x_continuous(breaks=scales::breaks_pretty(n=4)) +
  labs(title = "Predictor-tijd-effect op jaarlijkse uitkomstverandering: specifieke LMM's",
       x = "Effectgrootte (predictor x tijd), 95% BI", y = NULL) +
  theme_minimal() + theme(panel.border=element_rect(color="grey80",fill=NA),
                          panel.spacing.x=grid::unit(0.8,"lines"))

ggsave("forest_plot_interactieterm_specifiek.png", width = 13, height = 7, dpi = 300)


intercept_tabel <- bind_rows(intercept_resultaten_lijst)
if (nrow(intercept_tabel) > 0) {
  intercept_tabel <- intercept_tabel %>%
    mutate(uitkomst_label = unname(label_uitkomst[uitkomst]),
           predictor_label = unname(label_predictor[predictor]))
  p_intercept_specifiek <- ggplot(intercept_tabel, aes(x = estimate, y = predictor_label)) +
    geom_point(size = 2) + geom_errorbar(aes(xmin = conf.low, xmax = conf.high), width = .2) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
    facet_wrap(~uitkomst_label, scales = "free_x") +
    scale_x_continuous(breaks=scales::breaks_pretty(n=4)) +
    labs(title = "Geschatte modelintercepten per uitkomst: specifieke LMM's",
         x = "Geschatte intercept (95% BI)", y = NULL) +
    theme_minimal() + theme(panel.border=element_rect(color="grey80",fill=NA),
                            panel.spacing.x=grid::unit(0.8,"lines"))
  ggsave("forest_plot_intercepten_specifieke_modellen.png", p_intercept_specifiek, width = 10, height = 6, dpi = 300)
  write_xlsx(intercept_tabel, "intercepten_specifieke_modellen.xlsx")
}

# Forestplot voor de combimodellen
combi_plot_data <- combinatie_tabel %>%
  filter(grepl("^tijd_jaren_bl:", term)) %>%
  mutate(predictor_label = gsub("^tijd_jaren_bl:", "", term),
         predictor_label = unname(label_predictor[predictor_label]),
         uitkomst_label = unname(label_uitkomst[uitkomst]))
p_combi_forest <- ggplot(combi_plot_data, aes(x = estimate, y = predictor_label)) +
  geom_point(size = 2) + geom_errorbar(aes(xmin = conf.low, xmax = conf.high), width = .2) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  facet_wrap(~uitkomst_label, scales = "free_x") +
  labs(title = "Predictor-tijd-effect op jaarlijkse uitkomstverandering: combinatie-LMM",
       x = "Effect op verandering per jaar (95% BI)", y = NULL) +
  theme_minimal() + theme(panel.border=element_rect(color="grey80",fill=NA),
                          panel.spacing.x=grid::unit(0.8,"lines"))
ggsave("forest_plot_interactieterm_combinatiemodellen.png", p_combi_forest, width = 13, height = 7, dpi = 300)

combi_intercept_tabel <- bind_rows(combi_intercept_resultaten)
if (nrow(combi_intercept_tabel) > 0) {
  combi_intercept_tabel <- combi_intercept_tabel %>% mutate(uitkomst_label = unname(label_uitkomst[uitkomst]))
  p_intercept_combi <- ggplot(combi_intercept_tabel, aes(x = estimate, y = uitkomst_label)) +
    geom_point(size = 2) + geom_errorbar(aes(xmin = conf.low, xmax = conf.high), width = .2) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
    labs(title = "Geschatte modelintercepten per uitkomst: combinatie-LMM",
         x = "Geschatte intercept (95% BI)", y = NULL) + theme_minimal()
  ggsave("forest_plot_intercepten_combinatiemodellen.png", p_intercept_combi, width = 8, height = 5, dpi = 300)
  write_xlsx(combi_intercept_tabel, "intercepten_combinatiemodellen.xlsx")
}

# Predictor-specifieke tijdseffecten uit het combimodel; het intercept zelf is
# een schatting per uitkomstmodel en kan niet per predictor worden uitgesplitst.
combi_predictor_effecten <- combinatie_tabel %>%
  filter(grepl("^tijd_jaren_bl:", term)) %>%
  mutate(predictor = sub("^tijd_jaren_bl:", "", term),
         predictor_label=unname(label_predictor[predictor]),
         uitkomst_label=unname(label_uitkomst[uitkomst]))
if (nrow(combi_predictor_effecten) > 0) {
  p_combi_predictor_effecten <- ggplot(combi_predictor_effecten,
                                       aes(x=estimate, y=predictor_label)) +
    geom_vline(xintercept=0, linetype="dashed", color="grey40") +
    geom_point(size=2) + geom_errorbar(aes(xmin=conf.low, xmax=conf.high), width=.2) +
    facet_wrap(~uitkomst_label, scales="free_x") +
    scale_x_continuous(breaks=scales::breaks_pretty(n=4)) +
    labs(title="Predictor-tijd-effect per predictor binnen het combinatie-LMM",
         x="Effect op verandering per jaar (95% BI)", y=NULL) +
    theme_minimal() + theme(panel.border=element_rect(color="grey80",fill=NA),
                            panel.spacing.x=grid::unit(0.8,"lines"))
  ggsave("forestplot_predictoreffecten_combi_per_uitkomst.png",
         p_combi_predictor_effecten, width=13, height=7, dpi=300)
}

# Forestplots van de sensitiviteitsanalyses: hoofdanalyse (BL en FU1 vereist) naast
# sensitiviteitsanalyse (alleen BL vereist), per predictor en uitkomst.
maak_forest_sensitiviteit <- function(vergelijking, titel, bestandsnaam) {
  if (nrow(vergelijking) == 0) return(invisible(NULL))
  niveaus_analyse <- c("Hoofdanalyse (BL en FU1 vereist)", "Sensitiviteit (alleen BL vereist)")
  plot_data <- bind_rows(
    vergelijking %>% transmute(uitkomst, predictor, analyse=niveaus_analyse[1],
                               estimate=estimate_hoofd, conf.low=conf.low_hoofd,
                               conf.high=conf.high_hoofd),
    vergelijking %>% transmute(uitkomst, predictor, analyse=niveaus_analyse[2],
                               estimate=estimate_sensitiviteit, conf.low=conf.low_sensitiviteit,
                               conf.high=conf.high_sensitiviteit)) %>%
    filter(!is.na(estimate)) %>%
    mutate(predictor_label=unname(label_predictor[predictor]),
           uitkomst_label=factor(unname(label_uitkomst[uitkomst]), levels=c("EDSS","9HPT","T25FWT")),
           analyse=factor(analyse, levels=niveaus_analyse))
  if (nrow(plot_data) == 0) return(invisible(NULL))
  p <- ggplot(plot_data, aes(x=estimate, y=predictor_label, color=analyse)) +
    geom_vline(xintercept=0, linetype="dashed", color="grey40") +
    geom_point(size=2, position=position_dodge(width=.6)) +
    geom_errorbar(aes(xmin=conf.low, xmax=conf.high), width=.2, position=position_dodge(width=.6)) +
    facet_wrap(~uitkomst_label, scales="free_x", drop=TRUE) +
    scale_x_continuous(breaks=scales::breaks_pretty(n=4)) +
    scale_color_manual(values=c("#2166AC", "#B2182B"), name=NULL) +
    labs(title=titel,
         x="Effectgrootte (predictor x tijd), 95% BI", y=NULL) +
    theme_minimal() + theme(panel.border=element_rect(color="grey80",fill=NA),
                            panel.spacing.x=grid::unit(0.8,"lines"),
                            legend.position="bottom")
  ggsave(bestandsnaam, p, width=13, height=7, dpi=300)
}
maak_forest_sensitiviteit(vergelijking_sensitiviteit,
                          "Sensitiviteitsanalyse specifieke LMM's: predictor-tijd-effect in hoofdsubset en BL-subset",
                          "forest_plot_sensitiviteit_specifiek.png")
maak_forest_sensitiviteit(vergelijking_combi_sensitiviteit,
                          "Sensitiviteitsanalyse combinatie-LMM: predictor-tijd-effect in hoofdsubset en BL-subset",
                          "forest_plot_sensitiviteit_combinatiemodellen.png")

#---------------------------------------------------------------------
# 8. Modelvergelijking AIC/BIC en delta-AIC van specifieke LMM's ####
# Vergelijk specifieke en gecombineerde modellen alleen op dezelfde volledige dataset analysegroep en dezelfde observaties per uitkomstmaat.
modelcriteria_lijst <- list()
covariaten_ic <- c("leeftijd_onset_bl_c", "leeftijd_bl_c", "mstype_bl", "therapyline_bl", "gender_bl")
for (uitkomst_ic in uitkomsten) {
  data_ic <- filter_voor_model(ms_data_compleet, predictoren[1], uitkomst_ic, vereis_fu1=TRUE)
  if (n_distinct(data_ic$patient_id) < 20 || nrow(data_ic)==0) next
  
  for (predictor_ic in predictoren) {
    formule_ic <- as.formula(paste0(uitkomst_ic, " ~ tijd_jaren_bl * ",
                                    predictor_ic, " + ", paste(covariaten_ic, collapse=" + "), " + (1 | patient_id)"))
    model_ic <- tryCatch(lmer(formule_ic, data=data_ic, REML=FALSE, na.action=na.fail),
                         error=function(e) NULL)
    if (!is.null(model_ic)) modelcriteria_lijst[[paste(uitkomst_ic, predictor_ic)]] <-
      tibble(uitkomst=uitkomst_ic, model=paste("Specifiek:", predictor_ic),
             AIC=AIC(model_ic), BIC=BIC(model_ic),
             R2_marginaal=tryCatch(as.numeric(performance::r2_nakagawa(model_ic)$R2_marginal),error=function(e) NA_real_),
             R2_conditioneel=tryCatch(as.numeric(performance::r2_nakagawa(model_ic)$R2_conditional),error=function(e) NA_real_),
             n_patienten=as.integer(lme4::ngrps(model_ic)[1]), n_observaties=nobs(model_ic))
  }
  formule_combi_ic <- as.formula(paste0(uitkomst_ic, " ~ tijd_jaren_bl * (",
                                        paste(predictoren, collapse=" + "), ") + ",
                                        paste(covariaten_ic, collapse=" + "), " + (1 | patient_id)"))
  model_combi_ic <- tryCatch(lmer(formule_combi_ic, data=data_ic, REML=FALSE,
                                  na.action=na.fail), error=function(e) NULL)
  if (!is.null(model_combi_ic)) modelcriteria_lijst[[paste(uitkomst_ic, "combi")]] <-
    tibble(uitkomst=uitkomst_ic, model="Combi: alle predictoren",
           AIC=AIC(model_combi_ic), BIC=BIC(model_combi_ic),
           R2_marginaal=tryCatch(as.numeric(performance::r2_nakagawa(model_combi_ic)$R2_marginal),error=function(e) NA_real_),
           R2_conditioneel=tryCatch(as.numeric(performance::r2_nakagawa(model_combi_ic)$R2_conditional),error=function(e) NA_real_),
           n_patienten=as.integer(lme4::ngrps(model_combi_ic)[1]),
           n_observaties=nobs(model_combi_ic))
}
modelcriteria <- bind_rows(modelcriteria_lijst)
modelcriteria <- modelcriteria %>% mutate(uitkomst_label=factor(unname(label_uitkomst[uitkomst]), levels=c("EDSS","9HPT","T25FWT")))
if (nrow(modelcriteria)>0) {
  write_xlsx(modelcriteria, "modelvergelijking_AIC_BIC_gelijke_subset.xlsx")
  delta_aic_specifieke <- modelcriteria %>%
    filter(grepl("^Specifiek:", model)) %>%
    mutate(predictor=sub("^Specifiek: ", "", model),
           predictor_label=unname(label_predictor[predictor])) %>%
    group_by(uitkomst, uitkomst_label) %>%
    mutate(delta_AIC=AIC-min(AIC, na.rm=TRUE)) %>%
    ungroup() %>%
    arrange(uitkomst, delta_AIC)
  write_xlsx(delta_aic_specifieke, "delta_AIC_specifieke_LMM_gelijke_subset.xlsx")
  p_delta_aic_specifieke <- ggplot(delta_aic_specifieke,
                                   aes(x=predictor_label, y=delta_AIC)) +
    geom_col(fill="#2166AC", width=.72) +
    geom_hline(yintercept=2, linetype="dashed", color="grey45") +
    facet_wrap(~uitkomst_label, nrow=1, drop=FALSE) + coord_flip() +
    labs(title="ΔAIC van specifieke LMM's op dezelfde complete subset",
         x=NULL, y="ΔAIC ten opzichte van de beste specifieke LMM") +
    theme_minimal(base_size=10)
  ggsave("delta_AIC_specifieke_LMM_gelijke_subset.png",
         p_delta_aic_specifieke, width=16, height=6, dpi=300)
  for (criterium in c("AIC", "BIC")) {
    p_ic <- ggplot(modelcriteria, aes(x=model, y=.data[[criterium]], fill=model)) +
      geom_col(show.legend=FALSE) + facet_wrap(~uitkomst_label, scales="free_y") + coord_flip() +
      labs(title=paste("Vergelijking van specifieke en combinatie-LMM's op", criterium, "per uitkomst"),
           x=NULL, y=criterium) + theme_minimal()
    ggsave(paste0("modelvergelijking_", tolower(criterium), ".png"),
           p_ic, width=10, height=7, dpi=300)
  }
}

#---------------------------------------------------------------------
# 9. Trajectplots ####

# Maken van model voor vormen van trajectplot

maak_trajectplot <- function(data, predictor_col, uitkomst_col, vereis_fu1 = TRUE) {
  uitslag <- draai_model(data, predictor_col, uitkomst_col, vereis_fu1)
  if (is.null(uitslag$model)) return(NULL)
  
  voorspelling <- ggpredict(uitslag$model, terms = c("tijd_jaren_bl [all]", paste0(predictor_col, " [-2, -1, 0, 1, 2]")))
  
  ggplot(voorspelling, aes(x = x, y = predicted, color = group, fill = group)) +
    geom_line(linewidth = 1) +
    geom_ribbon(aes(ymin = conf.low, ymax = conf.high), alpha = 0.2, color = NA) +
    scale_color_viridis_d(option="viridis", end=.9, name="Baselinepredictor (SD)") +
    scale_fill_viridis_d(option="viridis", end=.9, guide = "none") +
    labs(title = paste("Modelvoorspeld verloop van", label_uitkomst[uitkomst_col],
                       "bij baseline", label_predictor[predictor_col]),
         x = "Tijd sinds baseline (jaren)", y = label_uitkomst[uitkomst_col],
         color = paste(label_predictor[predictor_col], "bij baseline")) +
    theme_minimal(base_size = 12)
}

# Het maken van trajectplots voor alle primaire specifieke modellen.
for (uitkomst in uitkomsten) {
  for (predictor in predictoren) {
    p <- maak_trajectplot(ms_data_compleet, predictor, uitkomst)
    if (!is.null(p)) {
      print(p)
      ggsave(paste0("traject_", uitkomst, "_", predictor, ".png"), plot = p,
             width = 8, height = 5.5, dpi = 300)
    }
  }
}

#---------------------------------------------------------------------
# 10. Aantallen overzicht en wegschrijven ####

# Een aantallen patienten overzicht voor de analyses in Deel 2. Model-N komt uit het gefitte model
# (ngrps/nobs), correlaties gebruiken paarsgewijs complete baselinegegevens.
n_deel2_specifiek <- resultaten_tabel %>% transmute(
  analyse="Specifiek LMM", uitkomst, predictor,
  n_patienten, n_observaties,
  selectie="Primaire subset uit Deel 1: alle drie uitkomsten BL+FU1 en alle acht predictoren/covariaten BL compleet"
)
n_deel2_combi <- combinatie_tabel %>% transmute(
  analyse="Combinatie-LMM", uitkomst, predictor=NA_character_,
  n_patienten, n_observaties,
  selectie="Primaire subset uit Deel 1: alle drie uitkomsten BL+FU1 en alle acht predictoren/covariaten BL compleet"
)
n_deel2_aic <- modelcriteria %>% transmute(
  analyse="AIC/BIC-modelvergelijking", uitkomst, predictor=model,
  n_patienten, n_observaties,
  selectie="Primaire subset uit Deel 1, ML-modellen met random intercept; lmer complete cases voor de betreffende modelvergelijking."
)
n_deel2_heatmap <- corr_df %>% filter(!is.na(n_pair)) %>% transmute(
  analyse="Spearman-correlatie baseline", uitkomst=var_row,
  predictor=var_col, n_patienten=as.integer(n_pair),
  n_observaties=as.integer(n_pair),
  selectie="Baseline; per correlatie alleen patiënten met beide betreffende waarden beschikbaar."
)
n_deel2_vif <- vif_baseline_tabel %>% transmute(
  analyse="Collineariteit tussen baselinepredictoren", uitkomst=NA_character_,
  predictor, n_patienten=as.integer(n_patienten),
  n_observaties=as.integer(n_patienten),
  selectie="Baseline complete cases voor alle acht predictoren."
)
n_deel2_trajecten <- n_deel2_specifiek %>% mutate(
  analyse="Voorspelde trajectplot (hergebruik specifiek LMM)",
  selectie=paste0(selectie," De plot is gebaseerd op hetzelfde gefitte model en dus dezelfde N.")
)
n_deel2_sens_spec <- if (nrow(vergelijking_sensitiviteit) > 0) {
  vergelijking_sensitiviteit %>% transmute(
    analyse="Sensitiviteit specifiek LMM (alleen BL vereist)", uitkomst, predictor,
    n_patienten=as.integer(n_patienten_sensitiviteit),
    n_observaties=as.integer(n_observaties_sensitiviteit),
    selectie="BL-subset: alle acht predictoren, alle drie uitkomsten en baselinecovariaten compleet op BL; geen FU1-eis.")
} else tibble()
n_deel2_sens_combi <- if (nrow(vergelijking_combi_sensitiviteit) > 0) {
  vergelijking_combi_sensitiviteit %>% transmute(
    analyse="Sensitiviteit combinatie-LMM (alleen BL vereist)", uitkomst, predictor=NA_character_,
    n_patienten=as.integer(n_patienten_sensitiviteit),
    n_observaties=as.integer(n_observaties_sensitiviteit),
    selectie="BL-subset: alle acht predictoren, alle drie uitkomsten en baselinecovariaten compleet op BL; geen FU1-eis.") %>%
    distinct()
} else tibble()
n_per_analyse_deel2 <- bind_rows(n_deel2_specifiek,n_deel2_combi,n_deel2_aic,
                                 n_deel2_heatmap,n_deel2_vif,n_deel2_trajecten,n_deel2_sens_spec,n_deel2_sens_combi) %>%
  arrange(factor(analyse,levels=c("Specifiek LMM","Combinatie-LMM",
                                  "Sensitiviteit specifiek LMM (alleen BL vereist)",
                                  "Sensitiviteit combinatie-LMM (alleen BL vereist)",
                                  "AIC/BIC-modelvergelijking","Voorspelde trajectplot (hergebruik specifiek LMM)",
                                  "Spearman-correlatie baseline","Collineariteit tussen baselinepredictoren")),
          uitkomst,predictor)
write_xlsx(n_per_analyse_deel2,"N_per_analyse_deel2.xlsx")


writeLines(capture.output(sessionInfo()), file.path("logs", "deel 2", "sessionInfo.txt"))
cat("\n\nDEEL 2 VOLTOOID.\nUitvoerbasis:", projectmap,
    "\nExcel:", file.path(projectmap, "excel", "deel 2"),
    "\nCSV:", file.path(projectmap, "csv", "deel 2"),
    "\nFiguren:", file.path(projectmap, "figuren"), "\n")

#---------------------------------------------------------------------
# EINDE ####