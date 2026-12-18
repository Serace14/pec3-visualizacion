# ==============================================================================
# TITLE: Visual analytics of hotel bookings data
# AUTHOR: Julià Minguillón
# DATE: September 2026
# ==============================================================================

# NOTE: this tutorial uses R + RStudio + some R packages to show the potential
# of using data visualization for inspecting and analyzing a data set. 
# We strongly recommend you to explore the following links to install software:
# 1) RStudio: https://posit.co/downloads/
# 2) ggplot2: https://ggplot2.tidyverse.org/
# 3) extensions: https://exts.ggplot2.tidyverse.org/gallery/

# ==============================================================================
# 0. PREGUNTAS INICIALES E HIPÓTESIS (antes de explorar y de consultar a la IA)
# ==============================================================================
# Autor de las respuestas: Sergio Jiménez Frago (sjimenezfr)
#
# P1. ¿Qué parte de las reservas se cancela y hay diferencias entre el hotel urbano
#     (Lisboa) y el resort (Algarve)?
#     Hipótesis: el hotel urbano cancela más, porque sus clientes (negocios, escapadas)
#     cambian de planes con más facilidad.
# P2. ¿Influye el origen del cliente en las cancelaciones?
#     Hipótesis: los residentes en Portugal cancelan más, porque viajan cerca y les
#     cuesta poco cambiar de fecha.
# P3. ¿Cómo cambia el precio (ADR) a lo largo del año en cada hotel?
#     Hipótesis: el resort es mucho más estacional (verano) que el hotel urbano.
#
# Las respuestas y lo que cambió durante la exploración están en las secciones 7 y 8.
# Nota: he añadido comentarios "RESPUESTA:" debajo de las preguntas del notebook.

# ------------------------------------------------------------------------------
# 1. LOAD PACKAGES
# ------------------------------------------------------------------------------

library("ggplot2")
library("ggstatsplot")
library("marimekko")
library("fitdistrplus")
library("MASS")
library("survival")
library("tidyverse")
library("lubridate")
library("countrycode")

# ------------------------------------------------------------------------------
# 2. DATA LOADING AND DIMENSIONS (N x M)
# ------------------------------------------------------------------------------

# We read the dataset in CSV format, with 119,390 rows and 32 columns:
x <- read.csv("hotel_bookings.csv", stringsAsFactors = TRUE)
dim(x)

# ------------------------------------------------------------------------------
# 3. DATA CLEANSING & NUMERICAL VARIABLES
# ------------------------------------------------------------------------------

# First, we'll inspect the data using the summary() function included in R:
summary(x)

# Some unexpected (outliers?) values for several variables can be observed.
# For instance:
# 1) A maximum of 55 in 'adults'
# 2) A maximum of 10 in 'children' (including also missing values)
# 3) A maximum of 10 in 'babies'
# 4) Negative values in the average daily rate ('adr') or very high

# Let's visualize the histogram of the variable 'adults' using ggplot2:
g=ggplot(data = x, aes(x = adults)) +
  geom_histogram(binwidth = 1, colour = "black", fill = "lightgray") +
  theme_light() +
  labs(title = "Distribution of Adults per Booking", x = "Number of Adults", y = "Count")
print(g)

# To analyze extreme values, we can map sorted observations to an index sequence:
g=ggplot(data = data.frame(index = 1:nrow(x), adults = sort(x$adults)), aes(x = index, y = adults)) +
  geom_point(alpha = 0.5, color = "darkblue") +
  theme_light() +
  labs(title = "Sorted Values of Adults", x = "Sorted Index", y = "Number of Adults")
print(g)

# Since this is an integer variable, we can use table() to see precise values:
table(x$adults, useNA="always")

# Remove all rows with reservations for 5 or more adults:
x <- x[x$adults < 5, ]

# Repeat this process with variables 'children' and 'babies' (Threshold < 5)
table(x$children, useNA = "always")
table(x$babies, useNA = "always")

# Replace NAs in children early so filtering doesn't drop them inadvertently
x[is.na(x$children),'children'] <- 0

# Filter out values 5 or greater
x <- x[x$children < 5 & x$babies < 5, ]

# Plot sorted values for 'adr' (average daily rate) using ggplot2:
g=ggplot(data = data.frame(index = 1:nrow(x), adr = sort(x$adr)), aes(x = index, y = adr)) +
  geom_point(alpha = 0.3, color = "darkred") +
  theme_light() +
  labs(title = "Sorted Average Daily Rate (ADR)", x = "Sorted Index", y = "ADR")
print(g)

# Eliminate extreme outliers and unexplained negative values and free stays (0):
x <- x[x$adr > 0 & x$adr < 1000, ]
# RESPUESTA: elimino 1.960 reservas con ADR <= 0 (gratuitas o errores, incluida una
# negativa de -6,38) y una de 5.400 €, claramente un error de registro.

# Improve the ADR histogram graph (Adequate titles, axis, etc.)
g=ggplot(data = x, aes(x = adr)) + 
  geom_histogram(bins = 60, colour = "white", fill = "steelblue") +
  theme_minimal() +
  labs(
    title = "Distribution of Average Daily Rate (ADR)",
    subtitle = "Cleaned dataset excluding outliers above $1,000",
    x = "Average Daily Rate (Euro)",
    y = "Number of Bookings"
  ) +
  scale_x_continuous(labels = scales::dollar_format(prefix = "€"))
print(g)

# Apply standard operational filters to clean remaining operational noise,
# we remove reservations with no people or for zero days:
x <- x[(x$stays_in_week_nights + x$stays_in_weekend_nights) > 0 & 
       (x$adults + x$children + x$babies) > 0, ]

# Estimate the distribution parameters visually, which are the nearest
# candidates?:
descdist(x$adr, boot = 1000)

# RESPUESTA: en el gráfico de Cullen y Frey la observación cae cerca de las zonas de
# la gamma y la lognormal (asimetría positiva, cola a la derecha), y la Weibull también
# es candidata; descarto la normal y la uniforme.

fit_weibull <- fitdist(x$adr, "weibull")
fit_gamma <- fitdist(x$adr, "gamma")
fit_lognormal <- fitdist(x$adr, "lnorm")

denscomp(list(fit_weibull, fit_gamma, fit_lognormal), main = "Histogram and Theoretical Densities", plotstyle = "ggplot", breaks=100)

cdfcomp(list(fit_weibull, fit_gamma, fit_lognormal), main = "Histogram and Theoretical Densities", plotstyle = "ggplot", breaks=100)

# which distribution fits better?
gofstat(list(fit_weibull, fit_gamma, fit_lognormal), 
         fitnames = c("Weibull", "Gamma", "Lognormal"))
# RESPUESTA: la gamma es la que mejor ajusta: tiene el menor AIC (1.214.197) y BIC y los
# menores estadísticos KS (0,038), Cramér-von Mises y Anderson-Darling. La lognormal queda
# segunda y la Weibull última. Con 117.000 datos todos los tests rechazan el ajuste
# perfecto, así que lo útil es comparar los criterios entre distribuciones.
         
# ------------------------------------------------------------------------------
# 4. CATEGORICAL VARIABLES
# ------------------------------------------------------------------------------

# Compare cost distribution between City Hotels and Resorts:
g=ggplot(data = x, aes(x = adr, fill = hotel)) + 
  geom_histogram(bins = 50, colour = "black", alpha = 0.7, position = "identity") +
  theme_light() +
  labs(title = "ADR Distribution by Hotel Type", x = "ADR", y = "Count")
print(g)

# Using a violin plot to see density detail alongside boxplot quartiles:
g=ggplot(data = x, aes(x = hotel, y = adr, fill = hotel)) + 
  geom_violin(alpha = 0.5) + 
  geom_boxplot(width = .1, outliers = FALSE) +
  coord_flip() + 
  theme_light() +
  labs(title = "ADR Density Comparison", x = "Hotel Type", y = "ADR")
print(g)

# Automated comparative statistical analysis with ggstatsplot, are 
# there differences in price depending on hotel type?
# Ask an AI how to interpret the results, is there a significant 
# difference between hotel types? 
g=ggbetweenstats(data = x, x = hotel, y = adr, type="nonparametric")
print(g)
# RESPUESTA: el gráfico combina violín, caja y puntos y aplica el test de Mann-Whitney
# (no paramétrico, porque el ADR no es normal). La diferencia es significativa
# (p < 0,001): mediana de 100 € en el City frente a 76,8 € en el resort. El tamaño del
# efecto (r biserial ~0,27) es pequeño-moderado: con tantos datos casi cualquier
# diferencia es significativa. Además el resort tiene más dispersión por la
# estacionalidad (ver sección 7.6), así que la diferencia depende del mes.

# Focus on high-volume tourist origins (countries with at least 1000 bookings)
# NOTE: xx is used as a subset of x, but this naming convention is not
# recommended
# NOTE: some countries are not recognized

x$country=as.character(x$country)

sapply(names(table(x$country)),function(x) { 
  countrycode(x, origin="iso3c", destination="country.name.en")})

x[x$country=="CN",'country']="CHN"
x[x$country=="TMP",'country']="TLS"
x[x$country=="NULL",'country']=NA 

x$country=as.character(droplevels(as.factor(x$country)))

xx <- x %>% group_by(country) %>% mutate(pais = n()) %>% filter(pais >= 1000)
xx$country <- factor(xx$country)

g=ggplot(data = xx, aes(x = reorder(country, -pais))) + 
  geom_bar(stat = "count", aes(fill = hotel)) +
  theme_light() + 
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
  labs(title = "Top Origin Countries (>=1000 bookings)", x = "Country", y = "Count")  # corrijo el título: el filtro es 1000
print(g)

# Are there differences in cancellation rates between residents 
# of Portugal (PRT) and the rest? some NAs arise!
x <- x %>% mutate(is_local = 
                  ifelse(country == "PRT", "Portugal Resident", "International"))

g=ggplot(data = x, aes(x = is_local, fill = as.factor(is_canceled))) +
  geom_bar(position = "fill") +
  theme_light() +
  labs(title = "Cancellation Proportions: Local vs International", x = "Guest Origin", y = "Proportion", fill = "Canceled (1=Yes)") +
  scale_y_continuous(labels = scales::percent)
print(g)

# Check relationship between cancellation and hotel types using a marimekko chart:
x$is_canceled <- as.factor(x$is_canceled)

g=ggplot(data = x) + 
  geom_marimekko(aes(fill = hotel),
                 formula = ~ hotel | is_canceled) +
  theme_marimekko() +
  labs(title = "Marimekko Plot: Cancellation by Hotel Type")
print(g)

# Which other type of graph could be used to represent this data?
# RESPUESTA: con solo dos hoteles, unas barras apiladas al 100 % (abajo) o simplemente
# dos barras con el % de cancelación son más fáciles de leer que el marimekko.
# A 100% stacked bar chart alternative for clear percentage view
g=ggplot(data = x, aes(x = hotel, fill = is_canceled)) +
  geom_bar(position = "fill") +
  theme_minimal() +
  labs(title = "Proportional Cancellation Rate by Hotel Type", x = "Hotel Type", y = "Percentage", fill = "Canceled") +
  scale_y_continuous(labels = scales::percent)
print(g)

# Visualizing cancellation trends by high-volume country (>1000 bookings):
g=ggplot(data = xx) + 
  geom_marimekko(aes(fill = is_canceled),
                 formula = ~ country | is_canceled) +
  theme_marimekko() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
  labs(title = "Marimekko: Cancellation by Country")
print(g)

# Improve the previous graph to make it more understandable
# RESPUESTA: ordeno los países por tasa de cancelación y añado etiquetas con el %.
# Portugal (58 %) destaca muchísimo sobre el resto (17-38 %): de aquí sale mi P2.
country_rates <- xx %>% 
  group_by(country) %>% 
  summarise(cancel_rate = mean(is_canceled == 1), count = n()) %>%
  arrange(-cancel_rate)

xx$country <- factor(xx$country, levels = country_rates$country)

g=ggplot(data = xx) + 
  geom_marimekko(aes(fill = is_canceled),
                 formula = ~ country | is_canceled) +
  geom_marimekko_label(aes(label = paste0(round(after_stat(.proportion) * 100, 1), "%"))) +
  theme_marimekko() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
  labs(title = "Sorted Marimekko: Countries Ordered by Cancellation Rate", 
       x = "Country Origin", fill = "Canceled Status")
print(g)

# ------------------------------------------------------------------------------
# 5. TIME-SERIES TRENDS
# ------------------------------------------------------------------------------
# Convert date components into a single timeline using lubridate:
x$dia <- as_date(paste0(x$arrival_date_year, '-', x$arrival_date_month, '-', x$arrival_date_day_of_month))

g=ggplot(data = x, aes(x = dia, color = as.factor(arrival_date_year))) + 
  geom_freqpoly(binwidth = 1) + 
  scale_color_manual(values = c("2015" = "tomato", "2016" = "mediumseagreen", "2017" = "royalblue")) + 
  theme_light() + 
  labs(title = "Daily Booking Arrivals Over Time", x = "Arrival Date", y = "Daily Total", color = "Year")
print(g)

# Improve and split the above graph by hotel type or country of origin:
g=ggplot(data = x, aes(x = dia, color = hotel)) + 
  geom_freqpoly(binwidth = 7) + # Grouped by week for smoother trends
  facet_wrap(~hotel, ncol = 1, scales = "free_y") +
  theme_minimal() + 
  labs(title = "Weekly Arrival Trends Split by Hotel Type", x = "Arrival Date", y = "Weekly Volume") +
  theme(legend.position = "none")
print(g)

# Locating peak volume dates:
max(table(x$dia))
which.max(table(x$dia))
sort(table(x$dia), decreasing = T)[1:10]
# RESPUESTA: el día con más llegadas previstas es el 5/12/2015 (439 reservas). Pero en
# la sección 7.1 compruebo que en estos 10 días se canceló el 57 % de las reservas:
# no son picos reales de ocupación.

# ------------------------------------------------------------------------------
# 6. FEATURE ENGINEERING: RULE-BASED CLASSIFICATION
# ------------------------------------------------------------------------------

# NOTE: stays_in_week_nights and stays_in_weekend_nights are not reliable
x$durada <- x$stays_in_week_nights + x$stays_in_weekend_nights
x$durada_OK=ifelse(x$durada<8,x$durada,"8+")

# 1=Monday, 2=Tuesday, ..., 7=Sunday
x$wdia=wday(x$dia, week_start=1, label=T)

# Relationship between length of stay, type of hotel and day of the week 
g=ggplot(x, aes(x=wdia))+
  geom_histogram(stat="count", alpha=0.8, aes(color=hotel))+facet_grid(hotel ~ durada_OK)
print(g)

g=ggplot(x, aes(x=durada_OK))+
  geom_histogram(stat="count", alpha=0.8, aes(color=hotel))+facet_grid(hotel ~ wdia)
print(g)

# type of stay
x$tipo <- "unknown"
x$tipo[wday(x$dia, week_start=7) %in% c(1,2,3,4,5) & 
       wday(x$dia, week_start=7)-1+x$durada <= 5] <- "work"
x$tipo[wday(x$dia, week_start=7) %in% c(5,6,7) & 
       wday(x$dia, week_start=7)-1+x$durada-4 <= 4] <- "weekend"
x$tipo[wday(x$dia, week_start=7) %in% c(1,7) &
       x$durada==7] <- "1 week package"
x$tipo[x$durada > 7] <- "vacation"

table(x$tipo)
# RESPUESTA: work 40.451, weekend 37.503, unknown 30.752, vacation 5.194 y
# 1 week package 3.495. La regla deja muchas reservas sin clasificar; no la uso en mi
# historia porque la duración de la estancia no está relacionada con mis preguntas.

# other possible variations:
#
# traveling with or without kids / time of year
# country of origin, EU vs World

# ------------------------------------------------------------------------------

# FINAL NOTE: Students should explore adding demographic or economic data
# to complete their own stories. Reference primary workflow design papers 
# can be found here:
# https://ieeexplore.ieee.org/stamp/stamp.jsp?arnumber=10891192

# ==============================================================================
# 7. EXPLORACIÓN PROPIA: ¿QUÉ ANTICIPA UNA CANCELACIÓN?
# ==============================================================================
# A partir de aquí amplío la exploración con mis preguntas (ver sección 0).
# Trabajo sobre x ya limpio. En la sección 4 is_canceled se convirtió en factor,
# así que creo una versión numérica (0/1) para poder calcular porcentajes.

x$cancel <- as.numeric(as.character(x$is_canceled))
xc <- x %>% filter(!is.na(country))   # quito las 467 reservas sin país
xc$origen <- ifelse(xc$country == "PRT", "Portugal", "Internacional")
xc$no_reemb <- xc$deposit_type == "Non Refund"

# Función auxiliar: número de reservas y % de cancelación por grupo
tasa <- function(d, ...) d %>% group_by(...) %>%
  summarise(reservas = n(), pct_cancel = round(100 * mean(cancel), 1), .groups = "drop")

# ------------------------------------------------------------------------------
# 7.1 Magnitud del problema
# ------------------------------------------------------------------------------
tasa(xc)
xc$noches <- xc$stays_in_week_nights + xc$stays_in_weekend_nights
sum(xc$noches * xc$cancel) / sum(xc$noches)                          # noches perdidas
sum(xc$adr * xc$noches * xc$cancel) / sum(xc$adr * xc$noches)        # ingresos (estimación)
# RESULTADO: se cancela el 37,6 % de las reservas y el 38 % de las noches
# (unos 16,7 M€ de 42,6 M€ reservados, estimando ingresos como ADR x noches).

# Reservas por fecha de llegada frente a llegadas reales (por semana)
semanal <- xc %>% mutate(semana = floor_date(dia, "week", week_start = 1)) %>%
  group_by(semana) %>% summarise(reservadas = n(), llegadas = sum(cancel == 0)) %>%
  slice(2:(n() - 1))   # quito la primera y la última semana, que están incompletas
g = ggplot(semanal, aes(x = semana)) +
  geom_ribbon(aes(ymin = llegadas, ymax = reservadas), fill = "#f47230", alpha = 0.25) +
  geom_line(aes(y = reservadas, colour = "Reservadas")) +
  geom_line(aes(y = llegadas, colour = "Llegadas reales")) +
  scale_colour_manual(values = c("Reservadas" = "grey55", "Llegadas reales" = "#257de0")) +
  theme_minimal() +
  labs(title = "Reservas con llegada cada semana frente a llegadas reales",
       subtitle = "La franja naranja son las cancelaciones", x = NULL, y = "Reservas", colour = NULL)
print(g)

# Los "días pico" de la sección 5, ¿lo eran de verdad?
top10 <- xc %>% count(dia, sort = TRUE) %>% head(10)
xc %>% filter(dia %in% top10$dia) %>% tasa(dia) %>% arrange(-reservas)
# RESULTADO: en los 10 días con más reservas se canceló el 57 % (8 de los 10 días
# superan el 49 %). Los picos de la sección 5 son, en gran parte, reservas que no llegaron.

# ------------------------------------------------------------------------------
# 7.2 Hipótesis 1 y 2: hotel y origen del cliente
# ------------------------------------------------------------------------------
tasa(xc, hotel)
tasa(xc, hotel, origen)
# RESULTADO: City 42,2 % frente a Resort 28,3 %. Portugal 58,1 % frente a
# internacional 23,8 %, y la diferencia aparece en los dos hoteles
# (City 66,7 vs 27,0; Resort 43,1 vs 16,7).

g = ggplot(tasa(xc, hotel, origen), aes(x = hotel, y = pct_cancel, fill = origen)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  geom_text(aes(label = paste0(pct_cancel, "%")), position = position_dodge(width = 0.7), vjust = -0.4, size = 3.5) +
  scale_fill_manual(values = c("Portugal" = "#f47230", "Internacional" = "#257de0")) +
  theme_minimal() +
  labs(title = "Porcentaje de reservas canceladas por hotel y origen", x = NULL, y = "% canceladas", fill = NULL)
print(g)

# ------------------------------------------------------------------------------
# 7.3 Contraste: ¿es el país o hay algo detrás? -> tipo de depósito
# ------------------------------------------------------------------------------
tasa(xc, deposit_type)
tasa(xc, deposit_type, origen)
# RESULTADO: las reservas "Non Refund" se cancelan en un 99,4 % (!). No tiene sentido
# para un cliente que ya ha pagado toda la estancia.

nr <- xc %>% filter(no_reemb)
nrow(nr)                                   # 14.572 reservas
mean(nr$origen == "Portugal")              # 97 % con país Portugal
mean(nr$hotel == "City Hotel")             # 88 % del City Hotel
prop.table(table(nr$market_segment))       # 63 % Groups, 34 % Offline TA/TO
prop.table(table(nr$distribution_channel)) # 94 % TA/TO (agencias y turoperadores)
median(nr$lead_time); median(xc$lead_time[xc$deposit_type == "No Deposit"])  # 183 vs 58 días
sum(nr$cancel) / sum(xc$cancel)            # 33 % de todas las cancelaciones
sum(nr$cancel[nr$origen == "Portugal"]) / sum(xc$cancel[xc$origen == "Portugal"])  # 52 % de las de Portugal
# INTERPRETACIÓN: parecen bloqueos de habitaciones de grupos hechos por agencias con
# mucha antelación y liberados después (o un problema de cómo se registra el depósito).
# No lo puedo confirmar con los datos, pero sí que distorsiona la comparación por país.

# Repito la comparación por origen sin estas reservas
tasa(xc %>% filter(!no_reemb), origen)
tasa(xc %>% filter(!no_reemb), hotel, origen)
# RESULTADO: Portugal 40 % frente a internacional 23 % -> la diferencia pasa de
# 34 a 17 puntos (se reduce a la mitad, pero no desaparece; en el resort sigue siendo grande).

# ------------------------------------------------------------------------------
# 7.4 Nueva pregunta: la antelación (lead_time)
# ------------------------------------------------------------------------------
xc$antelacion <- cut(xc$lead_time, c(-1, 7, 30, 90, 180, 1000),
                     labels = c("0-7", "8-30", "31-90", "91-180", ">180"))
tasa(xc, antelacion)
tasa(xc, antelacion, origen)
tasa(xc %>% filter(!no_reemb), antelacion, origen)
tasa(xc %>% filter(!no_reemb), hotel, antelacion)
# RESULTADO: de 9,8 % (0-7 días) a 57 % (>180 días). Sin las no reembolsables:
# de 9,3 % a 38,5 %. La subida aparece en los dos hoteles y en los dos orígenes; en los
# internacionales sube hasta los 3 meses (5,8 % -> 28,6 %) y después se estabiliza.
# Nota: con más de un año de antelación hay pocas reservas (2,7 %) y un comportamiento
# irregular (internacionales casi 0 %, Portugal casi 100 %), por eso agrupo en ">180".

g = ggplot(tasa(xc, hotel, origen, no_reemb, antelacion) %>%
             mutate(no_reemb = ifelse(no_reemb, "No reembolsable", "Resto")) %>%
             filter(reservas >= 30),
           aes(x = antelacion, y = pct_cancel, colour = origen, group = origen)) +
  geom_line(linewidth = 1) + geom_point(size = 2) +
  facet_grid(no_reemb ~ hotel) +
  scale_colour_manual(values = c("Portugal" = "#f47230", "Internacional" = "#257de0")) +
  theme_light() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "% de cancelación según días de antelación",
       subtitle = "Por hotel, origen y tipo de depósito (grupos con al menos 30 reservas)",
       x = "Días entre la reserva y la llegada", y = "% canceladas", colour = NULL)
print(g)

# Comprobación con un modelo logístico (efecto de cada variable controlando las demás)
m <- glm(cancel ~ log1p(lead_time) + origen + hotel + deposit_type + market_segment,
         data = xc %>% filter(market_segment != "Undefined"), family = binomial)
round(exp(coef(m)), 2)
# RESULTADO (odds ratios): la antelación sigue pesando con todo lo demás controlado
# (x1,6 por cada unidad de log(1+días)) y Portugal también (x5,4). El modelo confirma
# que el país no desaparece del todo: lo tengo en cuenta como limitación de la historia.

# ¿Se mantiene en los tres años?
tasa(xc %>% filter(!no_reemb), arrival_date_year, antelacion) %>%
  select(-reservas) %>% pivot_wider(names_from = antelacion, values_from = pct_cancel)
# RESULTADO: en los tres años se cancela mucho más con más de un mes de antelación
# (24-53 %) que en la última semana (8-10 %), aunque en 2016 el último tramo baja un poco.

# ------------------------------------------------------------------------------
# 7.5 ¿Con cuánto margen se cancela?
# ------------------------------------------------------------------------------
canc <- xc %>% filter(cancel == 1) %>%
  mutate(dias_antes = as.numeric(dia - as_date(reservation_status_date)))
quantile(canc$dias_antes, c(.25, .5, .75))
median(canc$dias_antes[!canc$no_reemb])
prop.table(table(cut(canc$dias_antes, c(-1, 7, 30, 90, 180, 1000))))
# RESULTADO: mediana de 54 días antes de la llegada (35 sin no reembolsables). Solo el
# 14 % se cancela en la última semana; el 65 % con más de un mes de margen.

g = ggplot(canc %>% filter(dias_antes <= 365), aes(x = dias_antes)) +
  geom_histogram(binwidth = 7, fill = "#257de0", colour = "white") +
  theme_minimal() +
  labs(title = "Días que faltaban para la llegada cuando se canceló",
       x = "Días antes de la llegada", y = "Reservas canceladas")
print(g)

# ------------------------------------------------------------------------------
# 7.6 Hipótesis 3: estacionalidad del precio (ADR)
# ------------------------------------------------------------------------------
xc$mes <- factor(xc$arrival_date_month, levels = month.name)
adr_mes <- xc %>% filter(cancel == 0) %>% group_by(hotel, mes) %>%
  summarise(adr_mediana = median(adr), .groups = "drop")
adr_mes %>% pivot_wider(names_from = hotel, values_from = adr_mediana)
g = ggplot(adr_mes, aes(x = mes, y = adr_mediana, colour = hotel, group = hotel)) +
  geom_line(linewidth = 1) + geom_point() +
  theme_minimal() + theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Tarifa media diaria (mediana) por mes de llegada", x = NULL, y = "ADR (€)", colour = NULL)
print(g)
# RESULTADO: el resort multiplica su tarifa en verano (agosto ~4 veces enero) y el City
# es mucho más estable. Confirma la hipótesis 3, pero es un resultado esperable.

# ==============================================================================
# 8. DE LA EXPLORACIÓN A LOS INSIGHTS
# ==============================================================================
# Revisión de mis hipótesis iniciales:
# - H1 (el City cancela más): se confirma (42 % frente a 28 %), pero en parte se explica
#   porque el 88 % de las reservas no reembolsables son del City.
# - H2 (Portugal cancela más): se confirma a primera vista, pero se matiza mucho: la
#   mitad de la diferencia viene de las reservas no reembolsables de grupos, y la
#   nacionalidad muchas veces no se conoce hasta el check-in (Antonio et al., 2019).
# - H3 (estacionalidad del resort): se confirma.
# - Nueva pregunta surgida en la exploración: la antelación, que acaba siendo la señal
#   más estable y la que el hotel conoce en el momento de reservar.

insights <- data.frame(
  Insight = c(
    "1. Cuanto más antelación, más cancelación",
    "2. Portugal cancela más del doble que el resto (58 % vs 24 %)",
    "3. El resort es mucho más estacional en precio que el hotel urbano"),
  Evidencia = c(
    "Tasa por tramos de lead_time: 9,8 % (0-7 días) -> 57 % (>180). Se repite en los dos hoteles, en los dos orígenes, sin no reembolsables (9 % -> 38 %) y en los tres años. En el modelo logístico sigue siendo significativa.",
    "Barras por origen y hotel (City 67 vs 27; Resort 43 vs 17). Odds ratio 5,4 en el modelo logístico.",
    "ADR mediana por mes (reservas no canceladas): resort 48 € en enero y 181 € en agosto; City entre 79 y 119 €. ggbetweenstats: diferencia significativa entre hoteles (Mann-Whitney, p < 0,001)."),
  Limitaciones = c(
    "Asociación, no causa. En internacionales se estabiliza a partir de 3 meses. Las reservas de más de un año son pocas e irregulares. Parte del efecto viene de las no reembolsables (antelación mediana 183 días).",
    "El 52 % de las cancelaciones de Portugal son reservas no reembolsables de grupos/agencias (99 % canceladas); sin ellas la diferencia se reduce a la mitad (40 % vs 23 %). La nacionalidad a menudo no se conoce hasta el check-in, que las canceladas nunca hacen.",
    "Resultado esperable (turismo de sol y playa). Solo dos hoteles. El ADR de agosto puede estar influido por el tipo de habitación y el número de huéspedes."),
  Decision = c(
    "ELEGIDO como mensaje principal: es estable en todos los segmentos, se conoce al reservar (accionable) y tiene interés para un responsable de ingresos.",
    "INTEGRADO como giro de la historia: es la primera sospecha y su contraste explica por qué no la elijo como mensaje.",
    "DESCARTADO: está bien sustentado pero es poco sorprendente y no conecta con el problema de las cancelaciones."),
  stringsAsFactors = FALSE)
print(insights, right = FALSE)
# View(insights)   # en RStudio se ve mejor como tabla

# ==============================================================================
# 9. DEL INSIGHT A LA HISTORIA (COMPONENTE 2)
# ==============================================================================
# 2.1 Selección del insight
# - Qué he descubierto: el riesgo de cancelación crece con la antelación de la reserva,
#   y buena parte del aparente "efecto Portugal" se debe a bloqueos de grupo no
#   reembolsables que casi nunca llegan.
# - Qué lo sustenta: tasas por tramos de antelación (secciones 7.3 y 7.4), su repetición
#   por hotel, origen, depósito y año, y el modelo logístico.
# - Por qué es relevante: más de un tercio de las reservas (y ~16,7 M€ estimados) no se
#   materializa; saber qué reservas tienen más riesgo ayuda a decidir la sobreventa
#   (overbooking) y las condiciones de los grupos.
# - Público: dirección y responsables de ingresos (revenue management) de los hoteles,
#   que conocen el negocio pero no son analistas de datos.
# - Por qué este y no otro: es estable, se conoce en el momento de reservar y permite
#   actuar; el del país es menos fiable y el del precio es poco sorprendente.
#
# Big Idea INICIAL: "Los clientes residentes en Portugal cancelan más del doble que los
#   internacionales, así que el origen es el principal factor de riesgo de cancelación."
# Big Idea FINAL: "La antelación, y no el país, es la señal más fiable para anticipar una
#   cancelación: buena parte del aparente efecto Portugal procede de bloqueos de grupo no
#   reembolsables que casi nunca llegan."
# Motivo del cambio: al cruzar con deposit_type vi que el 52 % de las cancelaciones de
#   Portugal son de un único tipo de reserva anómalo, y el artículo original indica que la
#   nacionalidad no siempre se conoce hasta el check-in. El efecto país no desaparece,
#   pero no es una base sólida para decidir.
#
# 2.2 Objetivo y público
# - Objetivo: que un responsable de ingresos entienda qué reservas tienen más riesgo de
#   no llegar y por qué no debe fiarse del país, para ajustar la sobreventa por antelación.
# - Público: no técnico; por eso uso porcentajes, pocos tipos de gráfico y texto corto.
#
# Storyboard (una sección por paso, con navegación fija arriba)
# 1. El problema: 3 cifras clave + serie semanal reservas vs llegadas reales (área
#    naranja = canceladas). Mensaje: más de un tercio no llega; los picos son falsos.
# 2. Primera sospecha: barras por origen y hotel. Mensaje: Portugal cancela más del doble.
# 3. El giro: cifras de las reservas no reembolsables + barra apilada de su peso en las
#    cancelaciones. Interacción: casilla para excluirlas, que actualiza el gráfico 2.
# 4. La señal robusta: líneas de % cancelación por antelación (Portugal, internacional,
#    total), con filtro por hotel y casilla de no reembolsables.
# 5. Cuándo se cancela: barras con el margen hasta la llegada. Mensaje: hay tiempo para
#    revender.
# 6. Conclusiones: Big Idea, 3 recomendaciones y limitaciones.
#
# 2.3 Herramienta: página web con HTML, CSS y D3.js (fichero único). La elijo porque
#   permite una narrativa con scroll, controlar todos los detalles visuales y añadir
#   interacción con un propósito concreto (excluir las no reembolsables y filtrar por
#   hotel). Los datos los agrego antes en R y los incrusto en la página.
#
# 2.4 Decisiones de diseño
# - Colores con significado fijo en toda la historia: naranja = Portugal, azul =
#   internacional, gris = total o resto, verde azulado = no reembolsables. Paleta
#   comprobada para daltonismo y siempre con etiquetas directas (no depende solo del color).
# - Barras horizontales para comparar porcentajes entre grupos; líneas para la
#   antelación porque es una variable ordenada; barras para el margen de cancelación.
# - Un único eje en cada gráfico, ejes desde 0 %, rejilla suave y etiquetas solo en los
#   valores importantes; tooltips con el número de reservas y "Ver datos" con la tabla.
# - Tipografía sans serif (Source Sans 3) y títulos que dicen la conclusión.

# ==============================================================================
# 10. USO DE LA IA
# ==============================================================================
# Herramienta: Claude (Anthropic), asistente conversacional, diciembre de 2026.
# La he usado como apoyo para entender el código R, contrastar interpretaciones,
# organizar la narrativa y programar la página D3. Las decisiones finales son mías y
# todas las cifras están comprobadas ejecutando este notebook.
#
# | Fase | Consulta | Aportación de la IA | Verificación y decisión |
# |------|----------|---------------------|-------------------------|
# | Exploración de datos | "¿Qué me dice gofstat y cómo interpreto el gráfico de ggbetweenstats?" | Explicó los criterios AIC/BIC y KS, y el test de Mann-Whitney con el tamaño del efecto (r biserial). | Lo comprobé con la documentación de fitdistrplus y ggstatsplot y con la salida del notebook. Aceptado. |
# | Validación de insights | "Si veo que los residentes en Portugal cancelan más, ¿qué otras variables debería mirar antes de concluir?" | Propuso cruzar con deposit_type, lead_time y market_segment y recordó que la nacionalidad suele registrarse en el check-in. | Hice las tablas cruzadas y el modelo logístico (sección 7) y lo contrasté con el artículo original. Aceptado, pero corregí una idea: el efecto país no desaparece, se reduce a la mitad. |
# | Construcción narrativa | "¿Qué estructura y qué gráficos usarías para explicar esto a un responsable de hotel no técnico?" | Propuso la estructura problema - sospecha - giro - señal - acción y una página HTML con D3, y me ayudó a escribir el código. | Revisé que cada gráfico usara las mismas cifras que el notebook. Descarté un mapa por país (reforzaba el mensaje que quería matizar) y agrupé las reservas de más de 180 días porque las de más de un año eran pocas e irregulares. |
#
# Referencia: Antonio, N., de Almeida, A. y Nunes, L. (2019). Hotel booking demand
# datasets. Data in Brief, 22, 41-49. https://doi.org/10.1016/j.dib.2018.11.126
