################################################################################
##  VDF_portail.R  -  version 4
##  Calcule toutes les données du portail climatique (dossier data/ du site)
##
##  Nouveautés de la version 4 :
##   - température moyenne du jour = (TN + TX) / 2, partout sur le site
##     (la version 3 utilisait la colonne TM de Météo-France)
##   - vague de froid = au moins 3 jours consécutifs sous le P10,
##     dont au moins 1 jour de « pic » sous le P5
##
##  Aucun package à installer. Pour lancer : tout sélectionner, puis Exécuter.
################################################################################

## ---- 1. REGLAGES ------------------------------------------------------------

RACINE  <- "D:/Climat_perso/DATA PERSO/VDF"
SORTIE  <- file.path(RACINE, "portail_v4", "data")  # les fichiers à envoyer sur GitHub

VILLES <- list(
  list(slug = "dijon",        ville = "Dijon",        poste = "21473001", station = "DIJON-LONGVIC",
       lat = 47.267833, lon = 5.088333, alti = 219, dossier = "VDF COTE_D'OR/DONNEES_DIJON/Donnees"),
  list(slug = "bergerac",     ville = "Bergerac",     poste = "24037005", station = "BERGERAC",
       lat = 44.822833, lon = 0.524167, alti = 49,  dossier = "VDF DORDOGNE/Donnees_Bergerac/Donnees"),
  list(slug = "metz",         ville = "Metz",         poste = "57039001", station = "METZ-FRESCATY",
       lat = 49.0695,   lon = 6.125333, alti = 192, dossier = "VDF Moselle/DONNEES METZ/Donnees"),
  list(slug = "saint-girons", ville = "Saint-Girons", poste = "09289001", station = "ST GIRONS",
       lat = 43.005333, lon = 1.106833, alti = 414, dossier = "VDF ARIEGE/Donnees_ST_Girons/Donnees")
)

HIVERS      <- 1991:2026       # hiver N = décembre N-1, janvier N, février N
HIVERS_REF  <- 1991:2020       # période de référence (normales et percentiles)
P_SEUIL     <- 10              # percentile du seuil de vague de froid
P_PIC       <- 5               # percentile du pic
DUREE_MIN   <- 3               # jours consécutifs sous P_SEUIL
PIC_MIN     <- 1   # jours sous P_PIC exigés dans l'épisode (0 = pas de critère)
SPAN        <- 0.75
TAUX_MIN    <- 0.9             # part de jours disponibles pour qu'un hiver soit « complet »

## ---- 2. LECTURE DES FICHIERS METEO-FRANCE (Q_xx_..._RR-T-Vent) ---------------

lire_station <- function(v) {
  ## On cherche aussi dans les sous-dossiers : Windows décompresse souvent
  ## « Q_21_...csv.gz » dans un DOSSIER nommé « Q_21_...csv » qui contient le vrai fichier.
  motif <- paste0("(^|/)Q_", substr(v$poste, 1, 2), "_[^/]*RR-T-Vent")
  chercher <- function(ou) {
    if (!dir.exists(ou)) return(character(0))
    f <- list.files(ou, recursive = TRUE)                       # les fichiers seulement, jamais les dossiers
    f <- f[grepl(motif, f, ignore.case = TRUE) & grepl("(\\.csv|\\.gz|/[^./]+)$", f, ignore.case = TRUE)]
    file.path(ou, f)
  }
  dossier <- file.path(RACINE, v$dossier)
  fic <- chercher(dossier)
  if (!length(fic)) fic <- chercher(RACINE)
  if (!length(fic)) stop("Aucun fichier Q_", substr(v$poste, 1, 2), "_...RR-T-Vent trouvé pour ", v$ville, " dans ", dossier)
  ## « latest » en dernier : en cas de doublon de date, c'est lui qui est gardé
  fic <- fic[order(grepl("latest", fic, ignore.case = TRUE), file.mtime(fic))]
  poste <- paste0("^\"?0*", sub("^0+", "", v$poste), "\"?;")
  tout <- lapply(fic, function(f) {
    cat("   lecture :", basename(f), "\n")
    con <- gzfile(f, "r"); on.exit(close(con))      # lit aussi bien .csv que .csv.gz
    entete <- gsub("[^A-Z0-9_;]", "", toupper(readLines(con, 1, warn = FALSE)))
    noms <- strsplit(entete, ";", fixed = TRUE)[[1]]
    garde <- character(0)
    repeat {
      l <- readLines(con, 100000, warn = FALSE)
      if (!length(l)) break
      garde <- c(garde, l[grepl(poste, l, useBytes = TRUE)])
    }
    if (!length(garde)) return(NULL)
    x <- read.table(text = garde, sep = ";", quote = "\"", col.names = noms, fill = TRUE,
                    colClasses = "character", comment.char = "", na.strings = c("", "NA"), check.names = FALSE)
    manque <- setdiff(c("AAAAMMJJ", "TN", "TX"), names(x))
    if (length(manque)) stop("Colonnes absentes de ", basename(f), " : ", paste(manque, collapse = ", "))
    num <- function(n) as.numeric(sub(",", ".", x[[n]], fixed = TRUE))
    ## code qualité 2 = valeur douteuse : écartée
    valide <- function(n) { a <- num(n); q <- paste0("Q", n); if (q %in% names(x)) a[which(num(q) == 2)] <- NA; a }
    data.frame(d = as.Date(x$AAAAMMJJ, "%Y%m%d"), tn = valide("TN"), tx = valide("TX"))
  })
  x <- do.call(rbind, tout)
  if (is.null(x)) stop("Station ", v$poste, " absente des fichiers de ", v$ville)
  x <- x[!is.na(x$d), ]
  x <- x[!duplicated(x$d, fromLast = TRUE), ]
  x <- x[order(x$d), ]
  ## LA température du jour : moyenne de la minimale et de la maximale.
  ## Si l'une des deux manque, le jour est manquant (on ne mélange pas avec TM).
  x$t <- round((x$tn + x$tx) / 2, 2)
  x
}

## ---- 3. OUTILS STATISTIQUES --------------------------------------------------

hiver_de <- function(d) as.integer(format(d, "%Y")) + (format(d, "%m") == "12")
libelle  <- function(h) sprintf("%d-%02d", h - 1L, h %% 100L)
moy      <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)

tendance <- function(x, y) {
  ok <- !is.na(y); x <- x[ok]; y <- y[ok]; n <- length(y)
  if (n < 10) return(list(pente_decennie = NA, p = NA, n = n))
  ij <- which(upper.tri(matrix(0, n, n)), arr.ind = TRUE)
  dy <- y[ij[, 2]] - y[ij[, 1]]
  b  <- median(dy / (x[ij[, 2]] - x[ij[, 1]]))
  S  <- sum(sign(round(dy, 9)))                               # Mann-Kendall
  tt <- as.numeric(table(round(y, 9)))
  va <- (n * (n - 1) * (2 * n + 5) - sum(tt * (tt - 1) * (2 * tt + 5))) / 18
  z  <- if (va > 0) S / sqrt(va) else 0
  m  <- lm(y ~ x)
  p_ols <- if (length(unique(y)) > 1) summary(m)$coefficients[2, 4] else NA
  list(pente_decennie = signif(10 * b, 4), ordonnee = signif(median(y - b * x), 4), p = signif(2 * pnorm(-abs(z)), 4),
       n = n, x_debut = min(x), x_fin = max(x), pente_ols_decennie = signif(10 * unname(coef(m)[2]), 4),
       p_ols = signif(p_ols, 4), sens = sign(S))
}

lisser <- function(h, y, complet) {
  vide <- rep(NA_real_, length(h)); ok <- complet & !is.na(y)
  if (sum(ok) < 10) return(list(m = vide, b = vide, h = vide))
  f <- loess(y ~ h, data = data.frame(h = h[ok], y = y[ok]), span = SPAN, degree = 2)
  p <- predict(f, data.frame(h = h), se = TRUE); k <- qt(0.975, p$df)
  r <- function(x) round(as.numeric(x), 2)
  list(m = r(p$fit), b = r(p$fit - k * p$se.fit), h = r(p$fit + k * p$se.fit))
}

## ---- 4. CALCUL POUR UNE VILLE -------------------------------------------------

calculer <- function(v) {
  cat("\n==", v$ville, "==\n")
  brut <- lire_station(v)
  ## calendrier complet, pour que tout jour absent soit bien compté comme manquant
  jours <- data.frame(d = seq(as.Date(sprintf("%d-12-01", min(HIVERS) - 1L)), as.Date(sprintf("%d-03-01", max(HIVERS))) - 1, by = "day"))
  jours <- cbind(jours, brut[match(jours$d, brut$d), c("tn", "tx", "t")])
  jours$mois <- format(jours$d, "%m"); jours$hiver <- hiver_de(jours$d)
  q <- jours[jours$mois %in% c("12", "01", "02"), ]; rownames(q) <- NULL
  derniere <- max(brut$d[!is.na(brut$t)])

  ref   <- q$hiver %in% HIVERS_REF
  seuil <- round(unname(quantile(q$t[ref], P_SEUIL / 100, na.rm = TRUE, type = 7)), 4)
  pic   <- round(unname(quantile(q$t[ref], P_PIC   / 100, na.rm = TRUE, type = 7)), 4)
  normale <- mean(q$t[ref], na.rm = TRUE)

  ## -- Épisodes : suites de jours sous le P10, assez longues, avec assez de jours de pic
  q$e <- NA_integer_; ep <- list(); sans_pic <- 0L
  for (h in HIVERS) {
    i <- which(q$hiver == h); sous <- !is.na(q$t[i]) & q$t[i] < seuil
    r <- rle(sous); fin <- cumsum(r$lengths); deb <- fin - r$lengths + 1
    for (k in which(r$values & r$lengths >= DUREE_MIN)) {
      j <- i[deb[k]:fin[k]]; t <- q$t[j]; n_pic <- sum(t < pic)
      if (n_pic < PIC_MIN) { sans_pic <- sans_pic + 1L; next }
      id <- length(ep) + 1L; q$e[j] <- id
      ep[[id]] <- data.frame(id = id, hiver = h, debut = format(q$d[j[1]]), fin = format(q$d[j[length(j)]]),
        duree = length(j), n_pic = n_pic, t_min = min(t), date_t_min = format(q$d[j[which.min(t)]]),
        t_moy = round(mean(t), 2), severite = round(sum(seuil - t), 1),
        debut_tronque = deb[k] == 1, fin_tronque = fin[k] == length(i), en_cours = q$d[j[length(j)]] == derniere)
    }
  }
  noms_ep <- c("id", "hiver", "debut", "fin", "duree", "n_pic", "t_min", "date_t_min", "t_moy", "severite", "debut_tronque", "fin_tronque", "en_cours")
  episodes <- if (length(ep)) as.list(do.call(rbind, ep)) else setNames(rep(list(character(0)), length(noms_ep)), noms_ep)

  ## -- Bilan par hiver
  H <- do.call(rbind, lapply(HIVERS, function(h) {
    x <- q[q$hiver == h, ]; k <- which(episodes$hiver == h)
    g <- !is.na(x$tn) & !is.na(x$tx)
    ext <- function(z) if (all(is.na(z))) list(NA_real_, NA_character_) else list(min(z, na.rm = TRUE), format(x$d[which.min(z)]))
    a <- ext(x$tn); b <- ext(x$tx)
    data.frame(hiver = h, label = libelle(h), n_episodes = length(k), jours_vdf = sum(as.numeric(episodes$duree[k])),
      jours_pic = sum(as.numeric(episodes$n_pic[k])), severite = round(sum(pmax(seuil - x$t[!is.na(x$e)], 0)), 1),
      moyenne = moy(x$t), t_min = if (all(is.na(x$t))) NA else min(x$t, na.rm = TRUE),
      n_gel = sum(x$tn < 0, na.rm = TRUE), n_sans_degel = sum(x$tx < 0, na.rm = TRUE),
      tn_min = a[[1]], date_tn_min = a[[2]], tx_min = b[[1]], date_tx_min = b[[2]],
      taux_dispo = mean(!is.na(x$t)), taux_dispo_gel = mean(g), en_cours = derniere < max(x$d))
  }))
  H$ecart <- H$moyenne - normale
  H$complet <- H$taux_dispo >= TAUX_MIN & !H$en_cours; H$complet_gel <- H$taux_dispo_gel >= TAUX_MIN & !H$en_cours
  L <- lisser(H$hiver, H$ecart, H$complet)
  tend <- function(y, ok) tendance(H$hiver, ifelse(ok, y, NA))
  tendances <- list(anomalie = tend(H$ecart, H$complet), jours_vdf = tend(H$jours_vdf, H$complet),
    n_episodes = tend(H$n_episodes, H$complet), severite = tend(H$severite, H$complet),
    n_gel = tend(H$n_gel, H$complet_gel), n_sans_degel = tend(H$n_sans_degel, H$complet_gel),
    tn_min = tend(H$tn_min, H$complet_gel), tx_min = tend(H$tx_min, H$complet_gel))
  R <- H[H$hiver %in% HIVERS_REF & H$complet_gel, ]
  hivers <- list(hiver = H$hiver, label = H$label, n_episodes = H$n_episodes, jours_vdf = H$jours_vdf, jours_pic = H$jours_pic,
    severite = H$severite, t_moy = round(H$moyenne, 2), anomalie = round(H$ecart, 2), t_min = H$t_min,
    loess = L$m, loess_bas = L$b, loess_haut = L$h, n_gel = H$n_gel, n_sans_degel = H$n_sans_degel,
    tn_min = H$tn_min, date_tn_min = H$date_tn_min, tx_min = H$tx_min, date_tx_min = H$date_tx_min,
    taux_dispo = round(H$taux_dispo, 3), taux_dispo_gel = round(H$taux_dispo_gel, 3),
    en_cours = H$en_cours, complet = H$complet, complet_gel = H$complet_gel)

  ## -- Normale jour par jour : moyenne 1991-2020 de chaque date, lissée sur 15 jours
  md  <- format(q$d, "%m-%d")
  cal <- format(seq(as.Date("1999-12-01"), as.Date("2000-02-29"), by = "day"), "%m-%d")   # avec le 29 février
  parjour <- vapply(cal, function(z) moy(q$t[ref & md == z]), 0)
  lisse <- vapply(seq_along(cal), function(i) moy(parjour[max(1, i - 7):min(length(cal), i + 7)]), 0)

  ## -- Mois par mois
  un_mois <- function(mm) {
    x <- q[q$mois == mm, ]; norm <- mean(x$t[x$hiver %in% HIVERS_REF], na.rm = TRUE)
    m  <- vapply(HIVERS, function(h) moy(x$t[x$hiver == h]), 0)
    tx <- vapply(HIVERS, function(h) mean(!is.na(x$t[x$hiver == h])), 0)
    ok <- tx >= TAUX_MIN; l <- lisser(HIVERS, m - norm, ok)
    list(normale = round(norm, 2), tendance = tendance(HIVERS, ifelse(ok, m - norm, NA)),
      serie = list(hiver = HIVERS, annee = HIVERS - (mm == "12"), label = libelle(HIVERS), t_moy = round(m, 2),
        anomalie = round(m - norm, 2), loess = l$m, loess_bas = l$b, loess_haut = l$h, taux_dispo = round(tx, 3), complet = ok))
  }

  meta <- list(version_donnees = 4, ville = v$ville, slug = v$slug, station = v$station, num_poste = v$poste,
    lat = v$lat, lon = v$lon, alti = v$alti, variable = "Tm",
    variable_libelle = "temp\u00e9rature moyenne quotidienne (Tm)", formule = "(Tn + Tx) / 2",
    seuil = round(seuil, 2), percentile = P_SEUIL, seuil_pic = round(pic, 2), percentile_pic = P_PIC, pic_min = PIC_MIN,
    suites_sans_pic = sans_pic, normale_djf = round(normale, 2), duree_min = DUREE_MIN,
    hiver_ref = range(HIVERS_REF), hiver_analyse = range(HIVERS), taux_ref = round(mean(!is.na(q$t[ref])), 3),
    premiere_date = format(min(brut$d[!is.na(brut$t)])), derniere_date = format(derniere),
    jours_manquants = sum(is.na(q$t) & q$d <= derniere),
    normale_gel = round(mean(R$n_gel), 1), normale_sans_degel = round(mean(R$n_sans_degel), 1),
    normale_tn_min = round(mean(R$tn_min), 1), normale_tx_min = round(mean(R$tx_min), 1),
    loess_span = SPAN, taux_min_hiver = TAUX_MIN, genere_le = format(Sys.time(), "%Y-%m-%d %H:%M"),
    source = paste0("M\u00e9t\u00e9o-France, donn\u00e9es climatologiques de base quotidiennes (meteo.data.gouv.fr), Licence Ouverte Etalab 2.0"),
    tendances = tendances)

  cat(sprintf("   P10 = %.2f   P5 (pic) = %.2f   normale = %.2f\n", seuil, pic, normale))
  cat(sprintf("   %d vagues de froid (%d suites de %d j ou plus écartées faute de pic)\n", length(ep), sans_pic, DUREE_MIN))
  cat("   dernière donnée :", format(derniere), "| jours d'hiver manquants :", meta$jours_manquants, "\n")
  if (length(ep)) print(as.data.frame(episodes)[, c("debut", "fin", "duree", "n_pic", "t_min", "severite")], row.names = FALSE)

  list(meta = meta, hivers = hivers, episodes = episodes,
    quotidien = list(d = format(q$d), t = q$t, tn = q$tn, tx = q$tx, e = q$e),
    normale_quotidienne = list(md = cal, t = round(unname(lisse), 1)),
    mois = list(dec = un_mois("12"), jan = un_mois("01"), fev = un_mois("02")))
}

## ---- 5. ECRITURE DES FICHIERS DU SITE ------------------------------------------

json <- function(x, tableau = FALSE) {
  if (is.list(x)) return(paste0("{", paste0("\"", names(x), "\":", mapply(json, x, names(x) %in% COLONNES), collapse = ","), "}"))
  s <- if (is.character(x)) paste0("\"", gsub("\"", "\\\\\"", gsub("\\\\", "\\\\\\\\", x)), "\"")
       else if (is.logical(x)) tolower(as.character(x))
       else format(x, digits = 15, scientific = FALSE, trim = TRUE, drop0trailing = TRUE)
  if (is.numeric(x)) s <- vapply(x, function(z) format(z, digits = 10, scientific = FALSE, trim = TRUE), "")
  s[is.na(x)] <- "null"
  if (tableau || length(x) != 1) paste0("[", paste(s, collapse = ","), "]") else s
}

ecrire <- function(texte, f) { con <- file(f, "wb"); on.exit(close(con)); writeBin(charToRaw(enc2utf8(texte)), con) }

dir.create(SORTIE, recursive = TRUE, showWarnings = FALSE)
faites <- character(0)
for (v in VILLES) {
  D <- tryCatch(calculer(v), error = function(e) { cat("   !! ERREUR :", conditionMessage(e), "\n"); NULL })
  if (is.null(D)) next
  ## ces colonnes restent des tableaux même s'il n'y a qu'un seul épisode
  COLONNES <- unique(c(names(D$episodes), names(D$hivers), names(D$quotidien)))
  meta <- { C0 <- COLONNES; COLONNES <- character(0); m <- json(D$meta); COLONNES <- C0; m }
  corps <- vapply(c("hivers", "episodes", "quotidien", "normale_quotidienne"), function(n) paste0("\"", n, "\":", json(D[[n]])), "")
  COLONNES <- character(0)
  corps <- c(paste0("\"meta\":", meta), corps, paste0("\"mois\":", json(D$mois)))
  ecrire(paste0("window.PORTAIL_DATA = window.PORTAIL_DATA || {};\nwindow.PORTAIL_DATA[\"", v$slug, "\"] = {",
                paste(corps, collapse = ","), "};\n"), file.path(SORTIE, paste0("vdf_", v$slug, ".js")))
  faites <- c(faites, v$slug)
  ## contrôle à l'oeil : Tm doit être la moyenne exacte de Tn et Tx
  if (v$slug == "dijon") for (i in which(D$quotidien$d %in% c("2009-12-19", "2009-12-20")))
    cat(sprintf("   contrôle %s : (Tn %.1f + Tx %.1f) / 2 = Tm %.2f\n", D$quotidien$d[i], D$quotidien$tn[i], D$quotidien$tx[i], D$quotidien$t[i]))
}
if (length(faites) == length(VILLES)) {
  ecrire(paste0("window.PORTAIL_VILLES = [", paste0("\"", faites, "\"", collapse = ","), "];\n"), file.path(SORTIE, "villes.js"))
  cat("\nTERMINE. Les", length(faites) + 1, "fichiers à envoyer sur GitHub (dossier data) sont ici :\n  ", SORTIE, "\n")
} else cat("\nATTENTION : seulement", length(faites), "ville(s) sur", length(VILLES), "- lis les erreurs ci-dessus avant d'envoyer quoi que ce soit.\n")
