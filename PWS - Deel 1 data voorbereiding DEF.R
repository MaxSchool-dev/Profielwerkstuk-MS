## Deel 1 datavoorbereiding
#
# Hierin wordt de data voorbereid op latere analyses en tabellen gemaakt van de eigenschappen van het cohort.
#
# Onderdelen:
# 1. Inladen librarys
# 2. Data inladen
# 3. Nieuwe kolommen vormen, meetmomenten controleren en data aanpassen
# 4. Splitsen patienten en controles
# 5. Normaliteit controleren en QQ plots opslaan
# 6. log2-transformatie + maken z-scores op HC
# 7. Standaardisatie binnen MS-groep
# 8. Overzichtstabel en baseline tabel
# 9. Wegschrijven 

#---------------------------------------------------------------------

# 1. Inladen library ####
library(tidyverse)
library(writexl)
library(openxlsx)

# Ervoor zorgen dat de uitvoer in de juiste mappen terechtkomt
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
if (file.exists(file.path(scriptmap, "PWS - Dataset origineel klaar.csv"))) {
  projectmap <- scriptmap
} else if (file.exists(file.path(dirname(scriptmap), "PWS - Dataset origineel klaar.csv"))) {
  projectmap <- dirname(scriptmap)
} else {
  projectmap <- scriptmap
}
setwd(projectmap)

# Alle uitvoer staat  in de volgende deelmappen.
uitvoermappen <- c("figuren/QQ plots/deel 1", "figuren/Overige figuren/deel 1",
                   "figuren/Forestplots/deel 1", "figuren/Heatmaps/deel 1",
                   "excel/deel 1", "csv/deel 1", "logs/deel 1")
for (d in uitvoermappen) dir.create(d, recursive=TRUE, showWarnings=FALSE)
cat("Uitvoermap Deel 1:", projectmap, "\n")
cat("  Excel:", file.path(projectmap, "excel", "deel 1"), "\n")
cat("  CSV:  ", file.path(projectmap, "csv", "deel 1"), "\n")
cat("  QQ-plots:", file.path(projectmap, "figuren", "QQ plots", "deel 1"), "\n")
write_xlsx <- function(x, path, ...) {
  stem <- tools::file_path_sans_ext(basename(path))
  if (is.data.frame(x) && ncol(x)==0) x <- tibble::tibble(Status="Geen resultaten beschikbaar")
  writexl::write_xlsx(x, file.path("excel", "deel 1", paste0(stem, ".xlsx")), ...)
  if (is.list(x) && !is.data.frame(x)) {
    noms <- names(x); if (is.null(noms)) noms <- paste0("feuille", seq_along(x))
    for (i in seq_along(x)) {
      tabnaam <- gsub("[^[:alnum:]_-]+", "_", noms[i])
      tab <- x[[i]]; if (is.data.frame(tab) && ncol(tab)==0) tab <- tibble::tibble(Status="Geen resultaten beschikbaar")
      utils::write.csv2(tab, file.path("csv", "deel 1", paste0(stem, "__", tabnaam, ".csv")), row.names=FALSE, na="")
    }
  } else utils::write.csv2(x, file.path("csv", "deel 1", paste0(stem, ".csv")), row.names=FALSE, na="")
}

#---------------------------------------------------------------------

# 2. Data inladen ####

ruwe_data <- read_csv2("PWS - Dataset origineel klaar.csv")
bronkolommen_audit <- tibble(bronkolom=names(ruwe_data))

#---------------------------------------------------------------------

# 3.Nieuwe kolommen vormen, meetmomenten controleren en data aanpassen ####

schone_data <- ruwe_data %>%
  rename(HPT9 = HPT, T25FWT = TWT) %>%
  mutate(
    patient_id = as.integer(factor(Subjcode)),
    tijd_jaren_bl = case_when(
      TimePoint == 1 ~ 0,
      TimePoint == 2 ~ time_1_to_2_years,
      TimePoint == 3 ~ time_1_to_3_years,
      TRUE ~ NA_real_
    ),
    # Als diagdur ontbreekt, blijft leeftijd_onset NA.
    leeftijd_onset = age - diagdur
  )
if (sum(is.na(schone_data$tijd_jaren_bl)) > 0) {
  warning(sum(is.na(schone_data$tijd_jaren_bl)),
          " rij(en) hebben geen berekende tijd sinds baseline, controleer dit")
}

# Controleer dat de dataset alleen de drie afgesproken meetmomenten bevat.
meetmoment_telling <- schone_data %>% count(TimePoint, name = "n_rijen")
print(meetmoment_telling)
onverwachte_meetmomenten <- setdiff(unique(stats::na.omit(schone_data$TimePoint)), 1:3)
if (length(onverwachte_meetmomenten) > 0) {
  stop("Onverwacht(e) TimePoint(s): ", paste(onverwachte_meetmomenten, collapse = ", "),
       ". Pas eerst de tijdsberekening aan.")
}
if (anyNA(schone_data$TimePoint)) {
  warning(sum(is.na(schone_data$TimePoint)), " rij(en) hebben een ontbrekend TimePoint.")
}

# Dubbele metingen per patiënt en meetmoment maken longitudinale analyses problematisch.
if (anyDuplicated(schone_data[c("patient_id", "TimePoint")])) {
  dubbele_metingen <- schone_data %>% count(patient_id, TimePoint) %>% filter(n > 1)
  print(dubbele_metingen)
  stop("Dubbele patient_id x TimePoint-rijen gevonden, los dit op in de brondata.")
}
# BrainPAD uitsluiten als deze niet betrouwbaar bepaald kon worden.
# Dit geldt bewust alleen voor de patiëntsubgroep met ontbrekende overige
# baseline-MRI; gezonde controles blijven beschikbaar voor de normering.
# Zie discussie voor de reden.

mri_overig <- c("nLesionVol", "nTBV", "nDGMV", "Cortex_thickness")
ids_brainpad_ongeldig <- schone_data %>%
  filter(subject_type == "Patient", TimePoint == 1, !is.na(Brain_PAD)) %>%
  group_by(patient_id) %>%
  summarise(geen_overige_mri = all(if_all(all_of(mri_overig), is.na)), .groups = "drop") %>%
  filter(geen_overige_mri) %>% pull(patient_id)
schone_data <- schone_data %>%
  mutate(Brain_PAD = if_else(patient_id %in% ids_brainpad_ongeldig, NA_real_, as.numeric(Brain_PAD)))
cat("Brain-PAD ontbrekend gemaakt voor ", length(ids_brainpad_ongeldig),
    " patienten; alle overige gegevens behouden.\n")
#---------------------------------------------------------------------

# 4. Splitsen patienten en controles ####

ms_data <- schone_data %>% filter(subject_type == "Patient")
hc_data <- schone_data %>% filter(subject_type == "(Healthy) Control")

# Kiezen referentieniveaus's voor latere analyses in deel 3.

factor_met_referentie <- function(x, referentie) {
  waarden <- as.character(x)
  aanwezige_waarden <- unique(stats::na.omit(waarden))
  if (!referentie %in% aanwezige_waarden) {
    stop("Referentieniveau '", referentie, "' ontbreekt. Aanwezige niveaus: ",
         paste(sort(aanwezige_waarden), collapse = ", "))
  }
  niveaus <- unique(c(referentie, sort(unique(stats::na.omit(waarden)))))
  factor(waarden, levels = niveaus)
}

n_distinct(ms_data$patient_id)
n_distinct(hc_data$patient_id)

#---------------------------------------------------------------------


# 5. Normaliteit controleren en QQ-plots opslaan ####

# Shapiro-Wilk test en QQ-plots voor het contoleren van de normaliteit worden gevormd en opgeslagen.

bl_check <- ms_data %>% filter(TimePoint == 1)

test_normaliteit <- function(x, naam) {
  x_clean <- x[is.finite(x)]
  if (length(x_clean) < 3) {
    warning("Te weinig eindige waarden voor Shapiro-Wilk: ", naam)
    normaliteit_resultaten[[naam]] <<- tibble(variabele=naam, n=length(x_clean), W=NA_real_, p_waarde=NA_real_)
    return(invisible(NA_real_))
  }
  if (length(x_clean) > 5000) x_clean <- sample(x_clean, 5000)
  sw <- shapiro.test(x_clean)
  normaliteit_resultaten[[naam]] <<- tibble(variabele=naam, n=length(x_clean), W=unname(sw$statistic), p_waarde=sw$p.value)
  cat("\n---", naam, "--- Shapiro-Wilk p =", format(sw$p.value, scientific = TRUE), "\n")
}
normaliteit_resultaten <- list()

plot_normaliteit <- function(x, naam, bestandsnaam = NULL) {
  x_clean <- x[is.finite(x)]
  if (length(x_clean) < 2) {
    warning("Te weinig eindige waarden om een QQ-plot te maken: ", naam)
    return(invisible(NULL))
  }
  oude_dev <- grDevices::dev.cur()
  if (!is.null(bestandsnaam)) {
    grDevices::png(bestandsnaam, width = 1800, height = 900, res = 180)
  }
  oude_par <- par(no.readonly = TRUE)
  on.exit({
    if (!is.null(bestandsnaam) && grDevices::dev.cur() != oude_dev) grDevices::dev.off()
    if (oude_dev != 1 && grDevices::dev.cur() == oude_dev) par(oude_par)
  }, add = FALSE)
  par(mfrow = c(1, 2))
  fase <- if (!is.null(bestandsnaam) && grepl("na_log2_transformatie", bestandsnaam)) {
    "na transformatie"
  } else {
    "voor transformatie"
  }
  hist(x_clean, main = paste("Verdeling van", naam, "—", fase), xlab = naam, col = "black")
  qqnorm(x_clean, main = paste("QQ-plot van", naam, "—", fase))
  qqline(x_clean, col = "red")
  par(mfrow = c(1, 1))
  invisible(NULL)
}

maak_plot_bestand <- function(naam, fase) {
  veilig <- gsub("[^A-Za-z0-9_-]", "_", naam)
  file.path("figuren", "QQ plots", "deel 1", paste0(fase, "_", veilig, ".png"))
}

alle_predictoren_ruw <- c(
  "NFL", "GFAP", "nMUCCA", "nLesionVol", "nTBV",
  "nDGMV", "Cortex_thickness", "Brain_PAD"
)
for (var in alle_predictoren_ruw) {
  test_normaliteit(bl_check[[var]], var)
}
for (var in alle_predictoren_ruw) {
  plot_normaliteit(bl_check[[var]], var, maak_plot_bestand(var, "voor_transformatie"))
}

alle_uitkomstmaten_ruw <- c("edss", "HPT9", "T25FWT")
for (var in alle_uitkomstmaten_ruw) {
  test_normaliteit(bl_check[[var]], var)
}
for (var in alle_uitkomstmaten_ruw) {
  plot_normaliteit(bl_check[[var]], var, maak_plot_bestand(var, "voor_transformatie"))
}

# Keuze voor eventuele log2-transformaties, na de ruwe normaliteitstesten.
# Deze keuze kan ik zelf maken door true/false in te voeren.
log_nfl <- TRUE
log_gfap <- TRUE
log_nlv <- TRUE
log_mucca <- TRUE
log_tbv <- FALSE
log_dgmv <- FALSE
log_cortthick <- FALSE
log_flags <- c(NFL=log_nfl, GFAP=log_gfap, nLesionVol=log_nlv,
               nMUCCA=log_mucca, nTBV=log_tbv, nDGMV=log_dgmv,
               Cortex_thickness=log_cortthick)
#---------------------------------------------------------------------

# 6. log2-transformatie + maken z-scores op HC ####

# QQ-plots en normaliteit na log2-transformatie, volgens de keuzes aan het einde van sectie 5.
for (var in names(log_flags[log_flags])) {
  x_trans <- log2(bl_check[[var]] + 0.0001)
  test_normaliteit(x_trans, paste(var, "(log2)"))
  plot_normaliteit(x_trans, paste(var, "(log2)"),
                   maak_plot_bestand(var, "na_log2_transformatie"))
}
# zscore_hcpmom is de complete functie om per tijdsmoment z-scores te maken.
# Begint met het kijen naar unieke meetmomenten en maakt een lege lijst om later
# de uitkomsten in op te slaan
hc_normering_audit <- list()
zscore_hcpmom <- function(predictor_naam, log_transform, hc_df, ms_df,
                          moment_var = "TimePoint") {
  momenten <- sort(unique(ms_df[[moment_var]]))
  resultaat_lijst <- list()
  
  for (m in momenten) {
    hc_moment <- hc_df %>% filter(.data[[moment_var]] == m)
    ms_moment <- ms_df %>% filter(.data[[moment_var]] == m)
    
    # Controleer het aantal bruikbare HC-rijen voor het huidige meetmoment
    n_bruikbaar <- sum(complete.cases(hc_moment[, c(predictor_naam, "age", "gender")]))
    
    # Als er minder dan 10 HC-rijen zijn, gebruik dan de HC-baseline (BL) als fallback
    fallback_t1_gebruikt <- n_bruikbaar < 10
    if (fallback_t1_gebruikt) {
      warning(paste0(
        predictor_naam, ", moment ", m,
        " heeft slechts ", n_bruikbaar, " HC-rijen. Baseline HC (T=1) wordt gebruikt als fallback."
      ))
      hc_moment <- hc_df %>% filter(.data[[moment_var]] == 1)
      n_bruikbaar <- sum(complete.cases(hc_moment[, c(predictor_naam, "age", "gender")]))
    }
    
    # Als de log transformatie op TRUE staat wordt hier een log2 transformatie uitgevoerd
    if (log_transform) {
      hc_moment[[predictor_naam]] <- log2(hc_moment[[predictor_naam]] + 0.0001)
      ms_moment[[predictor_naam]] <- log2(ms_moment[[predictor_naam]] + 0.0001)
    }
    
    # Regressiemodel voor correctie op leeftijd en geslacht
    model_hc <- lm(as.formula(paste(predictor_naam, "~ age + gender")), data = hc_moment)
    cat("\n-", predictor_naam, "- moment", m, "HC gebruikt =", n_bruikbaar, "-\n")
    print(summary(model_hc))
    coef_hc <- as.data.frame(coef(summary(model_hc)))
    coef_hc$term <- rownames(coef_hc)
    names(coef_hc) <- sub("Estimate", "estimate", names(coef_hc), fixed=TRUE)
    names(coef_hc) <- sub("Std. Error", "std_error", names(coef_hc), fixed=TRUE)
    names(coef_hc) <- sub("t value", "t_value", names(coef_hc), fixed=TRUE)
    names(coef_hc) <- sub("Pr(>|t|)", "p_waarde", names(coef_hc), fixed=TRUE)
    hc_normering_audit[[paste(predictor_naam, m, sep="_")]] <<- tibble::as_tibble(cbind(
      data.frame(predictor=predictor_naam, TimePoint=m, n_HC=nobs(model_hc),
                 T1_fallback_gebruikt=fallback_t1_gebruikt,
                 sigma_residueel=sigma(model_hc)),
      coef_hc[, intersect(c("term","estimate","std_error","t_value","p_waarde"), names(coef_hc)), drop=FALSE]
    ))
    
    # De berekening van z-scores
    voorspeld <- predict(model_hc, newdata = ms_moment)
    z <- (ms_moment[[predictor_naam]] - voorspeld) / sigma(model_hc)
    
    resultaat_lijst[[as.character(m)]] <- tibble(
      patient_id = ms_moment$patient_id,
      TimePoint  = m,
      z          = z
    )
  }
  
  bind_rows(resultaat_lijst)
}

# De functie zscore roept de vorige functie aan, geeft de z-scores een nieuwe naam
# en zorgt ervoor dat deze bij de klopende patient en moment worden toegevoegd
zscore <- function(ms_df, predictor_naam, log_flag, hc_df, nieuwe_kolomnaam) {
  z_resultaat <- zscore_hcpmom(predictor_naam, log_flag, hc_df, ms_df) %>%
    rename(!!nieuwe_kolomnaam := z)
  ms_df %>% left_join(z_resultaat, by = c("patient_id", "TimePoint"))
}

zhc_kolommen <- c(
  "zhc_NFL", "zhc_GFAP", "zhc_nLesionVol", "zhc_nMUCCA", 
  "zhc_nTBV", "zhc_nDGMV", "zhc_Cortex_thickness", "zhc_Brain_PAD"
)

# Hier wordt de functie gebruikt om de z-scores daadwerkelijk te maken
ms_data <- ms_data %>%
  zscore("NFL",              log_nfl,       hc_data, "zhc_NFL") %>%
  zscore("GFAP",             log_gfap,      hc_data, "zhc_GFAP") %>%
  zscore("nLesionVol",       log_nlv,       hc_data, "zhc_nLesionVol") %>%
  zscore("nMUCCA",           log_mucca,     hc_data, "zhc_nMUCCA") %>%
  zscore("nTBV",             log_tbv,       hc_data, "zhc_nTBV") %>%
  zscore("nDGMV",            log_dgmv,      hc_data, "zhc_nDGMV") %>%
  zscore("Cortex_thickness", log_cortthick, hc_data, "zhc_Cortex_thickness")

# Brain_PAD: geen regressie nodig, wel z-score per meetmoment met fallback op T=1
brain_pad_zscores <- list()
for (m in sort(unique(ms_data$TimePoint))) {
  hc_m <- hc_data %>% filter(TimePoint == m)
  if (sum(!is.na(hc_m$Brain_PAD)) < 10) {
    hc_m <- hc_data %>% filter(TimePoint == 1)
  }
  
  gem <- mean(hc_m$Brain_PAD, na.rm = TRUE)
  sdev <- sd(hc_m$Brain_PAD, na.rm = TRUE)
  ms_m <- ms_data %>% filter(TimePoint == m)
  
  brain_pad_zscores[[as.character(m)]] <- tibble(
    patient_id = ms_m$patient_id, 
    TimePoint  = m,
    zhc_Brain_PAD = (ms_m$Brain_PAD - gem) / sdev
  )
}

ms_data <- ms_data %>% left_join(bind_rows(brain_pad_zscores), by = c("patient_id", "TimePoint"))



# Controle op niet-eindige waarden
for (kol in zhc_kolommen) {
  if (kol %in% colnames(ms_data)) {
    n_extreem <- sum(!is.finite(ms_data[[kol]]) & !is.na(ms_data[[kol]]))
    if (n_extreem > 0) {
      warning(paste0(kol, ": ", n_extreem, " niet-eindige waarde(n), controleer de ruwe data op nulwaarden of andere extremen"))
    }
  }
}

#---------------------------------------------------------------------

# 7. Standaardisatie binnen MS-groep ####

standaardiseer <- function(x) as.numeric(scale(x))

# Bepalen gemiddelde baseline-niveau zodat het modelintercept niet de voorspelde uitkomst bij leeftijd 0 voorstelt.
gemiddelde_leeftijd_bl <- mean(ms_data$age[ms_data$TimePoint==1], na.rm=TRUE)
gemiddelde_leeftijd_onset_bl <- mean(
  ms_data$leeftijd_onset[ms_data$TimePoint==1], na.rm=TRUE)

# Standaardiseren z-scores binnen de MS-groep.
bl_predictoren <- ms_data %>%
  filter(TimePoint == 1) %>%
  distinct(patient_id, .keep_all = TRUE) %>% # Voorkomt dubbele baseline-rijen per patiënt
  mutate(
    NFL_std              = standaardiseer(zhc_NFL),
    GFAP_std             = standaardiseer(zhc_GFAP),
    nMUCCA_std           = standaardiseer(zhc_nMUCCA),
    nLesionVol_std       = standaardiseer(zhc_nLesionVol),
    nTBV_std             = standaardiseer(zhc_nTBV),
    nDGMV_std            = standaardiseer(zhc_nDGMV),
    Cortex_thickness_std = standaardiseer(zhc_Cortex_thickness),
    Brain_PAD_std        = standaardiseer(zhc_Brain_PAD),
    leeftijd_bl          = age,
    leeftijd_onset_bl    = leeftijd_onset,
    leeftijd_bl_c = leeftijd_bl - gemiddelde_leeftijd_bl,
    leeftijd_onset_bl_c = leeftijd_onset_bl - gemiddelde_leeftijd_onset_bl,
    mstype_bl = factor_met_referentie(mstype, "RR"),
    therapyline_bl = factor_met_referentie(therapyline, "None"),
    gender_bl = factor_met_referentie(gender, "female")
  ) %>%
  select(
    patient_id, NFL_std, GFAP_std, nMUCCA_std, nLesionVol_std, nTBV_std,
    nDGMV_std, Cortex_thickness_std, Brain_PAD_std,
    leeftijd_bl, leeftijd_onset_bl, leeftijd_bl_c,
    leeftijd_onset_bl_c, mstype_bl, therapyline_bl, gender_bl
  )

ms_data_compleet <- ms_data %>%
  left_join(bl_predictoren, by = "patient_id")

baseline_categorien <- ms_data_compleet %>% filter(TimePoint==1) %>%
  distinct(patient_id,.keep_all=TRUE)
categorische_baseline_audit <- bind_rows(lapply(
  c("mstype_bl", "therapyline_bl", "gender_bl"),
  function(var) {
    print(table(baseline_categorien[[var]], useNA="ifany"))
    as.data.frame(table(baseline_categorien[[var]], useNA="ifany"), stringsAsFactors=FALSE) %>%
      tibble::as_tibble() %>%
      setNames(c("niveau", "n")) %>% mutate(variabele=var, .before=1)
  }
))
write_xlsx(categorische_baseline_audit, "referentieniveaus_baseline.xlsx")

stopifnot(nrow(ms_data_compleet) == nrow(ms_data))

# Maken rijen en filter voor primaire analyse deel 2 voor gelijke subset BL en FU1
# alle uitkomstmaten verplicht. Daarnaast op BL alle covariaten en predictoren.

predictoren_bl_deel2 <- c(
  "NFL_std", "GFAP_std", "nMUCCA_std", "nLesionVol_std",
  "nTBV_std", "nDGMV_std", "Cortex_thickness_std", "Brain_PAD_std"
)
uitkomsten_deel2 <- c("edss", "HPT9", "T25FWT")
covariaten_bl_deel2 <- c(
  "leeftijd_bl", "leeftijd_onset_bl", "mstype_bl", "therapyline_bl", "gender_bl"
)

ids_bl_hoofdsubset_deel2 <- ms_data_compleet %>%
  filter(TimePoint == 1, !is.na(tijd_jaren_bl),
         if_all(all_of(c(predictoren_bl_deel2, uitkomsten_deel2,
                         covariaten_bl_deel2)), ~ !is.na(.))) %>%
  pull(patient_id) %>% unique()
ids_fu1_hoofdsubset_deel2 <- ms_data_compleet %>%
  filter(TimePoint == 2, !is.na(tijd_jaren_bl),
         if_all(all_of(uitkomsten_deel2), ~ !is.na(.))) %>%
  pull(patient_id) %>% unique()
ids_hoofdsubset_deel2 <- intersect(ids_bl_hoofdsubset_deel2,
                                   ids_fu1_hoofdsubset_deel2)
ms_data_compleet <- ms_data_compleet %>%
  mutate(hoofdsubset_deel2 = patient_id %in% ids_hoofdsubset_deel2)
ms_data_hoofdsubset_deel2 <- ms_data_compleet %>%
  filter(hoofdsubset_deel2)

cat("Deel 2 primaire subset:", length(ids_hoofdsubset_deel2),
    "patiënten; alle uitkomsten BL+FU1, alle predictoren en baselinecovariaten compleet op BL.\n")

#---------------------------------------------------------------------

# 8. Overzichtstabel en baseline tabel ####

# Functie voor berekening mean en sd of median en IQR

format_samenvatting <- function(x, gebruik_mean_sd = FALSE) {
  x_clean <- na.omit(x)
  if (length(x_clean) == 0) {
    return("-")
  }
  if (gebruik_mean_sd) {
    sprintf("%s (%s)", signif(mean(x_clean), 3), signif(sd(x_clean), 3))
  } else {
    sprintf(
      "%s (%s - %s)",
      signif(median(x_clean), 3),
      signif(quantile(x_clean, .25), 3),
      signif(quantile(x_clean, .75), 3)
    )
  }
}


# Maken n missend

maak_overzicht_rij <- function(label, var_naam, data, gebruik_mean_sd = FALSE, toon_missing = TRUE) {
  rij <- tibble(Variabele = label)
  for (tp in c(1, 2, 3)) {
    waarde <- data %>%
      filter(TimePoint == tp) %>%
      pull(all_of(var_naam))
    kolom <- c("BL", "FU1", "FU2")[tp]
    rij[[kolom]] <- format_samenvatting(waarde, gebruik_mean_sd)
    if (toon_missing) rij[[paste0("Missing_", kolom)]] <- as.character(sum(is.na(waarde)))
  }
  rij
}

# Maken van percentages
maak_overzicht_rij_percentage <- function(label, var_naam, female, data, toon_missing = TRUE) {
  rij <- tibble(Variabele = label)
  for (tp in c(1, 2, 3)) {
    kolom <- c("BL", "FU1", "FU2")[tp]
    waarde <- data %>%
      filter(TimePoint == tp) %>%
      pull(all_of(var_naam))
    waarde_clean <- na.omit(waarde)
    n_ja <- sum(waarde_clean == female)
    pct <- round(100 * n_ja / length(waarde_clean), 1)
    rij[[kolom]] <- sprintf("%d (%s%%)", n_ja, pct)
    if (toon_missing) rij[[paste0("Missing_", kolom)]] <- as.character(sum(is.na(waarde)))
  }
  rij
}

maak_overzicht_rij_categorisch <- function(label, var_naam, data, toon_missing = TRUE) {
  rij <- tibble(Variabele=label)
  for (tp in c(1,2,3)) {
    kolom <- c("BL","FU1","FU2")[tp]
    waarden <- data %>% filter(TimePoint==tp) %>% pull(all_of(var_naam)) %>% as.character()
    aantallen <- table(waarden, useNA="no")
    noemer <- sum(!is.na(waarden))
    rij[[kolom]] <- if (!noemer) "-" else paste(
      sprintf("%s: %d (%.1f%%)", names(aantallen), as.integer(aantallen), 100*as.integer(aantallen)/noemer),
      collapse="; "
    )
    if (toon_missing) rij[[paste0("Missing_",kolom)]] <- as.character(sum(is.na(waarden)))
  }
  rij
}

# Sectiekop voor een rij.
sectiekop <- function(titel, toon_missing = TRUE) {
  if (toon_missing) {
    tibble(Variabele=titel, BL="", Missing_BL="", FU1="", Missing_FU1="",
           FU2="", Missing_FU2="")
  } else {
    tibble(Variabele=titel, BL="", FU1="", FU2="")
  }
}

# Tabel samenstellen

maak_overzichtstabel <- function(data, toon_missing = TRUE) {
  bind_rows(
    sectiekop("Klinisch", toon_missing),
    maak_overzicht_rij_percentage("Vrouw, n (%)", "gender", "female", data, toon_missing=toon_missing),
    maak_overzicht_rij_categorisch("MS-type, n (%)", "mstype", data, toon_missing=toon_missing),
    maak_overzicht_rij_categorisch("Behandellijn, n (%)", "therapyline", data, toon_missing=toon_missing),
    maak_overzicht_rij("Leeftijd (jaar)", "age", data, toon_missing=toon_missing),
    maak_overzicht_rij("Ziekteduur (jaar)", "diagdur", data, toon_missing=toon_missing),
    maak_overzicht_rij("Leeftijd bij onset (jaar)", "leeftijd_onset", data, toon_missing=toon_missing),
    maak_overzicht_rij("Follow-upduur sinds baseline (jaar)", "tijd_jaren_bl", data, toon_missing=toon_missing),
    maak_overzicht_rij("EDSS", "edss", data, toon_missing=toon_missing),
    maak_overzicht_rij("9-HPT (sec)", "HPT9", data, toon_missing=toon_missing),
    maak_overzicht_rij("T25FWT (sec)", "T25FWT", data, toon_missing=toon_missing),
    sectiekop("MRI-maten", toon_missing),
    maak_overzicht_rij("nMUCCA (mm²/cm)", "nMUCCA", data, toon_missing=toon_missing),
    maak_overzicht_rij("nMUCCA (z-score, HC)", "zhc_nMUCCA", data, toon_missing=toon_missing),
    maak_overzicht_rij("nTBV (L/L eTIV)", "nTBV", data, toon_missing=toon_missing),
    maak_overzicht_rij("nTBV (z-score, HC)", "zhc_nTBV", data, toon_missing=toon_missing),
    maak_overzicht_rij("nDGMV (L/L eTIV)", "nDGMV", data, toon_missing=toon_missing),
    maak_overzicht_rij("nDGMV (z-score, HC)", "zhc_nDGMV", data, toon_missing=toon_missing),
    maak_overzicht_rij("Corticale dikte (mm)", "Cortex_thickness", data, toon_missing=toon_missing),
    maak_overzicht_rij("Cort. dikte (z-score, HC)", "zhc_Cortex_thickness", data, toon_missing=toon_missing),
    maak_overzicht_rij("nLV (genormaliseerd; mL/L eTIV)", "nLesionVol", data, toon_missing=toon_missing),
    maak_overzicht_rij("nLV (z-score, HC)", "zhc_nLesionVol", data, toon_missing=toon_missing),
    maak_overzicht_rij("Brain-PAD (jaar)", "Brain_PAD", data, toon_missing=toon_missing),
    maak_overzicht_rij("Brain-PAD (z-score, HC)", "zhc_Brain_PAD", data, toon_missing=toon_missing),
    sectiekop("Bloed-waardes", toon_missing),
    maak_overzicht_rij("sNfL (pg/mL)", "NFL", data, toon_missing=toon_missing),
    maak_overzicht_rij("sNfL (z-score, HC)", "zhc_NFL", data, toon_missing=toon_missing),
    maak_overzicht_rij("sGFAP (pg/mL)", "GFAP", data, toon_missing=toon_missing),
    maak_overzicht_rij("sGFAP (z-score, HC)", "zhc_GFAP", data, toon_missing=toon_missing)
  )
}
overzicht_tabel <- maak_overzichtstabel(ms_data_compleet, toon_missing=TRUE)

# nLesionVol is genormaliseerd T2-laesievolume (mL/L eTIV).
# Overzichtelijke tabel met eenheden voor in Excel
eenheden_per_variabele <- c(
  "Klinisch" = "", "Vrouw, n (%)" = "n (%)", "MS-type, n (%)" = "n (%)",
  "Behandellijn, n (%)" = "n (%)", "Leeftijd (jaar)" = "jaar",
  "Ziekteduur (jaar)" = "jaar", "Leeftijd bij onset (jaar)" = "jaar",
  "Follow-upduur sinds baseline (jaar)" = "jaar",
  "EDSS" = "EDSS-punten", "9-HPT (sec)" = "seconden", "T25FWT (sec)" = "seconden",
  "MRI-maten" = "", "nMUCCA (mm²/cm)" = "mm²/cm", "nMUCCA (z-score, HC)" = "SD-eenheden",
  "nTBV (L/L eTIV)" = "L/L eTIV (dimensieloos)", "nTBV (z-score, HC)" = "SD-eenheden",
  "nDGMV (L/L eTIV)" = "L/L eTIV (dimensieloos)", "nDGMV (z-score, HC)" = "SD-eenheden",
  "Corticale dikte (mm)" = "mm", "Cort. dikte (z-score, HC)" = "SD-eenheden",
  "nLV (genormaliseerd; mL/L eTIV)" = "mL/L eTIV", "nLV (z-score, HC)" = "SD-eenheden",
  "Brain-PAD (jaar)" = "jaar", "Brain-PAD (z-score, HC)" = "SD-eenheden",
  "Bloed-waardes" = "", "sNfL (pg/mL)" = "pg/mL", "sNfL (z-score, HC)" = "SD-eenheden",
  "sGFAP (pg/mL)" = "pg/mL", "sGFAP (z-score, HC)" = "SD-eenheden"
)
overzicht_tabel <- overzicht_tabel %>% mutate(Eenheid = unname(eenheden_per_variabele[Variabele])) %>%
  relocate(Eenheid, .after = Variabele)
print(overzicht_tabel)

overzicht_tabel_hoofdsubset_deel2 <- maak_overzichtstabel(
  ms_data_hoofdsubset_deel2, toon_missing=FALSE
) %>%
  mutate(Eenheid=unname(eenheden_per_variabele[Variabele])) %>%
  relocate(Eenheid, .after=Variabele)
print(overzicht_tabel_hoofdsubset_deel2)
eenheden_tabel <- tibble(
  Variabele = c("Leeftijd, ziekteduur en leeftijd bij onset", "EDSS", "9-HPT / HPT9", "T25FWT", "MUCCA (ruw)", "nMUCCA (MUCCA gedeeld door lengte)", "TBV (ruw)", "nTBV (TBV gedeeld door eTIV)", "DGMV (ruw)", "nDGMV (DGMV gedeeld door eTIV)", "Corticale dikte", "Ruwe T2-laesievolume (niet opgenomen in scriptdata)", "nLV (genormaliseerd: laesievolume gedeeld door eTIV)", "Brain-PAD", "sNfL", "sGFAP", "HC-z-scores en MS-gestandaardiseerde scores"),
  Eenheid = c("jaar", "EDSS-punten", "seconden", "seconden", "mm²", "mm²/cm", "L", "L/L eTIV (dimensieloos)", "L", "L/L eTIV (dimensieloos)", "mm", "mL (ruwe maat)", "mL/L eTIV", "jaar", "pg/mL", "pg/mL", "SD-eenheden (dimensieloos)")
)
# Maken van tabel in Excel.

wb_overzicht <- openxlsx::createWorkbook()
openxlsx::addWorksheet(wb_overzicht, "Overzicht")
openxlsx::writeDataTable(wb_overzicht, "Overzicht", overzicht_tabel, tableStyle = "TableStyleMedium2")
openxlsx::freezePane(wb_overzicht, "Overzicht", firstRow = TRUE, firstCol = TRUE)
openxlsx::setColWidths(wb_overzicht, "Overzicht", cols = 1, widths = 34)
openxlsx::setColWidths(wb_overzicht, "Overzicht", cols = 2, widths = 20)
openxlsx::setColWidths(wb_overzicht, "Overzicht", cols = 3:ncol(overzicht_tabel), widths = 16)
openxlsx::addWorksheet(wb_overzicht, "Hoofdsubset Deel 2")
openxlsx::writeDataTable(wb_overzicht, "Hoofdsubset Deel 2",
                         overzicht_tabel_hoofdsubset_deel2,
                         tableStyle="TableStyleMedium2")
openxlsx::freezePane(wb_overzicht, "Hoofdsubset Deel 2", firstRow=TRUE, firstCol=TRUE)
openxlsx::setColWidths(wb_overzicht, "Hoofdsubset Deel 2", cols=1, widths=34)
openxlsx::setColWidths(wb_overzicht, "Hoofdsubset Deel 2", cols=2, widths=20)
openxlsx::setColWidths(wb_overzicht, "Hoofdsubset Deel 2",
                       cols=3:ncol(overzicht_tabel_hoofdsubset_deel2), widths=16)
openxlsx::addWorksheet(wb_overzicht, "Eenheden")
openxlsx::writeDataTable(wb_overzicht, "Eenheden", eenheden_tabel, tableStyle = "TableStyleMedium2")
openxlsx::setColWidths(wb_overzicht, "Eenheden", cols = 1:2, widths = c(48, 38))
openxlsx::saveWorkbook(wb_overzicht, file.path("excel", "deel 1", "tabel_overzicht.xlsx"), overwrite = TRUE)
utils::write.csv2(overzicht_tabel, file.path("csv", "deel 1", "tabel_overzicht__Overzicht.csv"), row.names=FALSE, na="")
utils::write.csv2(eenheden_tabel, file.path("csv", "deel 1", "tabel_overzicht__Eenheden.csv"), row.names=FALSE, na="")
utils::write.csv2(overzicht_tabel_hoofdsubset_deel2, file.path("csv", "deel 1", "tabel_overzicht__Hoofdsubset_Deel_2.csv"), row.names=FALSE, na="")


# Baseline tabel

maak_rij <- function(label, absoluut, zscore = NULL, std = NULL) {
  tibble(
    Variabele = label,
    N_totaal = length(absoluut),
    N_missing = sum(is.na(absoluut)),
    Absoluut = format_samenvatting(absoluut),
    Z_score_HC = if (!is.null(zscore)) format_samenvatting(zscore) else "-",
    Gestandaardiseerd_MS = if (!is.null(std)) format_samenvatting(std) else "-"
  )
}

bl_data <- ms_data_compleet %>% filter(TimePoint == 1)
maak_categorische_baseline_rij <- function(label, x) {
  tab <- table(as.character(x), useNA="no")
  noemer <- sum(!is.na(x))
  tibble(Variabele=label, N_totaal=length(x), N_missing=sum(is.na(x)),
         Absoluut=if (!noemer) "-" else paste(
           sprintf("%s: %d (%.1f%%)", names(tab), as.integer(tab), 100*as.integer(tab)/noemer),
           collapse="; "), Z_score_HC="-", Gestandaardiseerd_MS="-")
}

tabel_baseline <- bind_rows(
  maak_categorische_baseline_rij("Geslacht, n (%)", bl_data$gender),
  maak_categorische_baseline_rij("MS-type, n (%)", bl_data$mstype),
  maak_categorische_baseline_rij("Behandellijn, n (%)", bl_data$therapyline),
  maak_rij("EDSS", bl_data$edss),
  maak_rij("9-HPT (sec)", bl_data$HPT9),
  maak_rij("T25FWT (sec)", bl_data$T25FWT),
  maak_rij("sNfL (pg/mL)", bl_data$NFL, bl_data$zhc_NFL, bl_data$NFL_std),
  maak_rij("sGFAP (pg/mL)", bl_data$GFAP, bl_data$zhc_GFAP, bl_data$GFAP_std),
  maak_rij("nMUCCA (mm²/cm)", bl_data$nMUCCA, bl_data$zhc_nMUCCA, bl_data$nMUCCA_std),
  maak_rij("nLV (genormaliseerd)", bl_data$nLesionVol, bl_data$zhc_nLesionVol, bl_data$nLesionVol_std),
  maak_rij("nTBV (L/L eTIV)", bl_data$nTBV, bl_data$zhc_nTBV, bl_data$nTBV_std),
  maak_rij("nDGMV (L/L eTIV)", bl_data$nDGMV, bl_data$zhc_nDGMV, bl_data$nDGMV_std),
  maak_rij("Corticale dikte (mm)", bl_data$Cortex_thickness, bl_data$zhc_Cortex_thickness, bl_data$Cortex_thickness_std),
  maak_rij("Brain-PAD (jaar)", bl_data$Brain_PAD, bl_data$zhc_Brain_PAD, bl_data$Brain_PAD_std)
)

print(tabel_baseline)
hc_bl <- hc_data %>% filter(TimePoint==1)
hc_baseline_tabel <- tibble(
  Kenmerk=c("Aantal gezonde controles", "Leeftijd (mediaan [IQR])", "Vrouw, n (%)"),
  Waarde=c(
    as.character(n_distinct(hc_bl$patient_id)),
    format_samenvatting(hc_bl$age),
    sprintf("%d (%.1f%%)", sum(hc_bl$gender=="female",na.rm=TRUE),
            100*mean(hc_bl$gender=="female",na.rm=TRUE))
  )
)
write_xlsx(list("Baseline MS"=tabel_baseline,"Gezonde controles"=hc_baseline_tabel),
           "tabel_baseline_overzicht.xlsx")

#---------------------------------------------------------------------

# 9. Wegschrijven ####

saveRDS(ms_data_compleet, "ms_data_voor_analyse.rds")

write_xlsx(ms_data_compleet, "ms_data_voor_analyse.xlsx")

# Bestanden voor rapportage en controle.
cohort_overzicht <- bind_rows(
  tibble(stap="Bronbestand", groep="Alle deelnemers",
         n_patienten=n_distinct(ruwe_data$Subjcode), n_rijen=nrow(ruwe_data)),
  tibble(stap="Na controles en splitsing", groep="Alle deelnemers",
         n_patienten=n_distinct(schone_data$patient_id), n_rijen=nrow(schone_data)),
  tibble(stap="Na splitsing", groep="MS-patiënten",
         n_patienten=n_distinct(ms_data$patient_id), n_rijen=nrow(ms_data)),
  tibble(stap="Na splitsing", groep="Gezonde controles",
         n_patienten=n_distinct(hc_data$patient_id), n_rijen=nrow(hc_data)),
  tibble(stap="Brain-PAD op ontbrekend gezet", groep="MS-patiënten zonder overige baseline-MRI",
         n_patienten=length(ids_brainpad_ongeldig), n_rijen=NA_integer_)
)
bezoeken_overzicht <- schone_data %>%
  group_by(subject_type, TimePoint) %>%
  summarise(n_patienten=n_distinct(patient_id), n_rijen=n(), .groups="drop")

# N per inhoudelijke overzichtsmaat en meetmoment, voor het volledige MS-cohort en de scenario-3 hoofdsubset van Deel 2.
n_variabelen_deel1 <- c(
  age="Leeftijd", diagdur="Ziekteduur", leeftijd_onset="Leeftijd bij onset",
  gender="Geslacht", mstype="MS-type", therapyline="Behandellijn",
  tijd_jaren_bl="Follow-upduur", edss="EDSS", HPT9="9-HPT", T25FWT="T25FWT",
  nMUCCA="nMUCCA", zhc_nMUCCA="nMUCCA HC-z-score", nTBV="nTBV",
  zhc_nTBV="nTBV HC-z-score", nDGMV="nDGMV", zhc_nDGMV="nDGMV HC-z-score",
  Cortex_thickness="Corticale dikte", zhc_Cortex_thickness="Corticale dikte HC-z-score",
  nLesionVol="nLV", zhc_nLesionVol="nLV HC-z-score", Brain_PAD="Brain-PAD",
  zhc_Brain_PAD="Brain-PAD HC-z-score", NFL="sNfL", zhc_NFL="sNfL HC-z-score",
  GFAP="sGFAP", zhc_GFAP="sGFAP HC-z-score"
)
n_variabelen_detail_deel1 <- purrr::map_dfr(
  c("Volledig PwMS-cohort","Primaire subset Deel 2"), function(groep) {
    dat <- if (groep=="Volledig PwMS-cohort") ms_data_compleet else ms_data_hoofdsubset_deel2
    purrr::map_dfr(names(n_variabelen_deel1), function(v) {
      purrr::map_dfr(c(1,2,3), function(tp) {
        d <- dat %>% filter(TimePoint==tp)
        tibble(analyse="Beschrijvende tabel Deel 1",groep=groep,
               variabele=unname(n_variabelen_deel1[v]),meetmoment=c("BL","FU1","FU2")[tp],
               n_patienten=n_distinct(d$patient_id[!is.na(d[[v]])]),
               n_observaties=sum(!is.na(d[[v]])),
               selectie=if (groep=="Volledig PwMS-cohort")
                 "Alle PwMS na vooraf ingestelde Brain-PAD-kwaliteitsregel; per maat alleen niet-missende waarden."
               else "Primaire subset: alle drie uitkomsten compleet op BL en FU1; alle acht baselinepredictoren en baselinecovariaten compleet op BL; per maat alleen niet-missende waarden.")
      })
    })
  }
)
cohort_n_deel1 <- cohort_overzicht %>% transmute(
  analyse=paste("Cohortflow:",stap),groep,
  variabele=NA_character_,meetmoment=NA_character_,n_patienten,
  n_observaties=n_rijen,
  selectie=case_when(
    grepl("Brain-PAD",stap) ~ "PwMS met Brain-PAD maar onvoldoende overige MRI-maten; Brain-PAD wordt voor deze subgroep op ontbrekend gezet.",
    grepl("Bronbestand",stap) ~ "Alle deelnemers uit bronbestand.",
    TRUE ~ "Na opschoning, meetmomentcontrole en splitsing in patiënt- en controlegroepen."
  ))
n_per_analyse_deel1 <- bind_rows(cohort_n_deel1,n_variabelen_detail_deel1)
write_xlsx(n_per_analyse_deel1,"N_per_analyse_deel1.xlsx")
write_xlsx(list("Cohort"=cohort_overzicht, "Per meetmoment"=bezoeken_overzicht,
                "Bronkolommen"=bronkolommen_audit),
           "cohort_en_meetmoment_audit.xlsx")
write_xlsx(bind_rows(normaliteit_resultaten), "shapiro_normaliteit_audit.xlsx")
write_xlsx(bind_rows(hc_normering_audit), "hc_normering_audit.xlsx")
writeLines(capture.output(sessionInfo()), file.path("logs", "deel 1", "sessionInfo.txt"))

cat(
  "\n Deel 1 data voorbereiding klaar. Aantal patienten:", n_distinct(ms_data_compleet$patient_id),
  "| Aantal HC", n_distinct(hc_data$patient_id), "| Aantal visites:", nrow(ms_data_compleet),
  "\nUitvoerbasis:", projectmap,
  "\nExcel:", file.path(projectmap, "excel", "deel 1"),
  "\nCSV:", file.path(projectmap, "csv", "deel 1"),
  "\nQQ-plots:", file.path(projectmap, "figuren", "QQ plots", "deel 1"), "\n"
)

#---------------------------------------------------------------------
# EINDE ####