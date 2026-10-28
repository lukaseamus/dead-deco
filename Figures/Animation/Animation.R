# 1. Experiment ####
# 1.1 Load data ####
require(tidyverse)
require(magrittr)
require(here)

# UK data (fresh mass only)
decouk <- here("Decomposition", "Decomposition_UK.csv") %>% 
  read_csv(col_types = list("f", "f", "f")) %>%
  mutate(Day = Hour / 24,
         # Replace 0 with small constant within balance measurement error
         # because the model is undefined for y = 0
         Final = if_else(Final == 0, 1e-5, Final)) %T>%
  print()

# Australian data (dry and fresh mass)
decoau <- here("Decomposition", "Decomposition_AU.csv") %>% 
  read_csv(col_types = list("f", "f", "f", "f")) %>%
  mutate(Deployment = Deployment %>% dmy(),
         Retrieval = Retrieval %>% dmy(),
         Day = Deployment %--% Retrieval / ddays(),
         Final = if_else(Final == 0, 1e-5, Final),
         Dry = if_else(Dry == 0, 1e-6, Dry)) %T>%
  print()

# Combined fresh mass
deco_fresh <- decoau %>%
  select(ID, Species, Treatment, Initial, 
         Final, Day, Initials) %>%
  bind_rows(decouk %>% select(-Hour)) %>%
  mutate(Ratio = Final / Initial) %T>%
  print()

# Initial dry-fresh mass ratio predictions
ratio_prior_posterior <- here("Decomposition", "RDS", "ratio_prior_posterior.rds") %>%
  read_rds() %T>%
  print()

# Dry mass ratio based on predicted initial dry mass and observed final dry mass
require(extraDistr)
require(tidybayes)
deco_dry <- decoau %>%
  left_join(
    ratio_prior_posterior %>%
      select(Species, beta, cv),
    by = "Species",
    relationship = "many-to-many"
  ) %>%
  droplevels() %>% # ratio_prior_posterior added levels
  mutate(
    mu = beta * Initial,
    sigma = cv * mu,
    Initial_dry = rtnorm( n() , mean = mu , sd = sigma , a = 0 ),
    Ratio = Dry / Initial_dry
  ) %>%
  summarise(
    Ratio_mean = mean(Ratio),
    Ratio_lwr = qi(Ratio, .width = 0.9)[1],
    Ratio_upr = qi(Ratio, .width = 0.9)[2],
    n = n(),
    .by = c(ID, Species, Treatment, Tank, Deployment, Initial, 
            Retrieval, Final, Dry, Initials, Notes, Day)
  ) %T>%
  print()

# Combine dry and fresh mass data
deco <- deco_dry %>%
  mutate(Mass = "Dry" %>% fct()) %>%
  bind_rows(deco_fresh %>%
              mutate(Mass = "Fresh" %>% fct()) %>%
              rename(Ratio_mean = Ratio)) %>%
  mutate(Species = Species %>% 
           fct_relevel("Laminaria digitata", "Ecklonia radiata")) %T>%
  print()

# Predictions
fresh_prediction <- here("Decomposition", "RDS", "fresh_prediction.rds") %>%
  read_rds() %T>%
  print()

dry_prediction <- here("Decomposition", "RDS", "dry_prediction.rds") %>%
  read_rds() %T>%
  print()

deco_prediction <- dry_prediction %>%
  mutate(Mass = "Dry" %>% fct()) %>%
  bind_rows(fresh_prediction %>%
              mutate(Mass = "Fresh" %>% fct())) %>%
  mutate(Species = Species %>% 
           fct_relevel("Laminaria digitata", "Ecklonia radiata")) %T>%
  print()

# Half-lives
fresh_k_prior_posterior <- here("Decomposition", "RDS", "fresh_k_prior_posterior.rds") %>%
  read_rds() %T>%
  print()

dry_k_prior_posterior <- here("Decomposition", "RDS", "dry_k_prior_posterior.rds") %>%
  read_rds() %T>%
  print()

deco_posterior <- dry_k_prior_posterior %>%
  mutate(Mass = "Dry" %>% fct()) %>%
  bind_rows(fresh_k_prior_posterior %>%
              mutate(Mass = "Fresh" %>% fct())) %>%
  mutate(
    Species = Species %>% 
      fct_relevel("Laminaria digitata", "Ecklonia radiata"),
    Treatment = Treatment %>% fct_relevel("Dead"),
    t0.5 = log(2) / k # Calculate half-life (days)
  ) %T>%
  print()

# Remove unneeded objects
rm(
  decoau, decouk, deco_fresh, deco_dry, ratio_prior_posterior,
  fresh_prediction, dry_prediction, fresh_k_prior_posterior, 
  dry_k_prior_posterior
)

# 1.2 Aesthetics ####
# Sort and ID data
deco %<>%
  filter(
    !(Species %in% c("Ecklonia radiata", "Amphibolis griffithii") &
        Mass == "Fresh")
  ) %>%
  droplevels() %>%
  arrange(Species, Treatment, Day) %>% # Sort so that points don't move far
  # IDs ensure transitions don't happen between facets
  mutate(id = row_number(), .by = c(Species, Treatment)) %>%
  mutate(id = id %>% interaction(Species) %>% as.integer()) %T>%
  print()

# Data points
deco_points <- deco %>%
  mutate(
    alpha = 0.5, # Baseline transparency
    colour = case_when( # Colours
      Species == "Ecklonia radiata" ~ "#c3b300",
      Species == "Amphibolis griffithii" ~ "#4a7518",
      Species == "Laminaria digitata" ~ "#333b08"
    )
  ) %>%
  rename(x = Day, y = Ratio_mean) %>% # Rename to x and y for consistency
  select(Species, Treatment, x, y, alpha, colour, id) %T>% # Select relevant variables
  print()

# Error bars
deco_bars <- deco %>%
  filter(Mass == "Dry") %>%
  droplevels() %>%
  mutate(Replicate = row_number()) %>%
  select(Species, Treatment, Replicate, Day, Ratio_lwr, Ratio_upr, id) %>%
  pivot_longer(cols = starts_with("Ratio"), values_to = "y") %>%
  rename(x = Day) %>%
  mutate(
    alpha = 0.5,
    colour = case_when(
      Species == "Ecklonia radiata" ~ "#c3b300",
      Species == "Amphibolis griffithii" ~ "#4a7518",
      Species == "Laminaria digitata" ~ "#333b08"
    )
  ) %>%
  select(-name) %T>%
  print()

# Lines
deco_line <- deco_prediction %>%
  filter(
    !(Species %in% c("Ecklonia radiata", "Amphibolis griffithii") &
        Mass == "Fresh")
  ) %>%
  droplevels() %>%
  select(Species, Treatment, Day, r_mu) %>%
  rename(x = Day, y = r_mu) %>%
  mutate(
    colour = case_when(
      Treatment == "Prior" ~ "#b5b8ba", # here I also have Prior
      Species == "Ecklonia radiata" &
        Treatment != "Prior" ~ "#c3b300",
      Species == "Amphibolis griffithii" &
        Treatment != "Prior" ~ "#4a7518",
      Species == "Laminaria digitata" &
        Treatment != "Prior" ~ "#333b08"
    )
  ) %T>%
  print()

# Ribbons
deco_ribbon <- deco_prediction %>%
  filter(
    !(Species %in% c("Ecklonia radiata", "Amphibolis griffithii") &
        Mass == "Fresh")
  ) %>%
  droplevels() %>%
  group_by(Species, Treatment, .width) %>%
  reframe(
    x = c(Day, rev(Day)),
    y = c(r_mu.upper, rev(r_mu.lower))
  ) %>%
  mutate(
    alpha = case_when(
      .width == .9 ~ .5, 
      .width == .8 ~ .4, 
      .width == .5 ~ .3
    ),
    fill = case_when(
      Treatment == "Prior" ~ "#b5b8ba",
      Species == "Ecklonia radiata" &
        Treatment != "Prior" ~ "#c3b300",
      Species == "Amphibolis griffithii" &
        Treatment != "Prior" ~ "#4a7518",
      Species == "Laminaria digitata" &
        Treatment != "Prior" ~ "#333b08"
    )
  ) %>%
  select(-.width) %T>%
  print()

# Densities
deco_dens <- deco_posterior %>%
  filter(
    !(Species %in% c("Ecklonia radiata", "Amphibolis griffithii") &
        Mass == "Fresh")
  ) %>%
  droplevels() %>%
  mutate(
    t0.5 = if_else(Species == "Laminaria digitata", log10(t0.5), t0.5),
    upr = case_when(
      Species == "Ecklonia radiata" ~ 80,
      Species == "Amphibolis griffithii" ~ 120,
      Species == "Laminaria digitata" ~ 6
    )
  ) %>%
  group_by(Species, Treatment) %>% 
  reframe(
    x = c(0, density(t0.5, n = 2^10, from = 0, to = first(upr), bw = first(upr) * 0.01)$x, first(upr)),
    y = c(0, density(t0.5, n = 2^10, from = 0, to = first(upr), bw = first(upr) * 0.01)$y, 0)
  ) %>%
  group_by(Species, Treatment) %>%
  mutate(
    # Riemann sum normalisation is not practical here
    # because the log10 densities are too large when
    # normalised over log intervals and too small when
    # properly normalised:
    # y = if_else(
    #   Species == "Laminaria digitata",
    #   y * 3 / sum( y[-1] * diff(10^x) ),
    #   y * 3 / sum( y[-1] * diff(x) )
    # )
    # I could normalise by peak height but that's not
    # ideal, so I'll set a different area per species:
    y = if_else(
      Species == "Laminaria digitata",
      y * .189 / ( sum(y) * ( x[3] - x[2] ) ),
      y * 3 / ( sum(y) * ( x[3] - x[2] ) )
    )
  ) %>%
  ungroup() %T>%
  print()

deco_dens %<>%
  mutate(
    fill = case_when(
      Treatment == "Prior" ~ "#b5b8ba",
      Species == "Ecklonia radiata" &
        Treatment != "Prior" ~ "#c3b300",
      Species == "Amphibolis griffithii" &
        Treatment != "Prior" ~ "#4a7518",
      Species == "Laminaria digitata" &
        Treatment != "Prior" ~ "#333b08"
    )
  ) %T>%
  print()

# Illustrations
deco_image <- deco %>%
  distinct(Species, Treatment) %>%
  mutate(
    image = case_when(
      Species == "Ecklonia radiata" & Treatment != "Prior" ~ 
        here("Figures", "Illustrations", "Ecklonia.pdf"),
      Species == "Amphibolis griffithii" & Treatment != "Prior" ~ 
        here("Figures", "Illustrations", "Amphibolis.pdf"),
      Species == "Laminaria digitata" & Treatment != "Prior" ~ 
        here("Figures", "Illustrations", "Laminaria digitata.pdf")
    ),
    alpha = 1, # baseline opacity
    x = 75, y = 1.5
  ) %T>%
  print()

# 1.3 Static figures ####
# Define custom theme
mytheme <- theme(
  panel.background = element_blank(),
  panel.grid.major = element_blank(),
  panel.grid.minor = element_blank(),
  panel.border = element_blank(),
  plot.margin = margin(0.2, 0.7, 0.2, 0.2, unit = "cm"),
  axis.line = element_line(),
  axis.title = element_text(size = 12, hjust = 0),
  axis.text = element_text(size = 10, colour = "black"),
  axis.ticks.length = unit(.25, "cm"),
  axis.ticks = element_line(colour = "black", lineend = "square"),
  legend.key = element_blank(),
  legend.key.width = unit(.25, "cm"),
  legend.key.height = unit(.45, "cm"),
  legend.key.spacing.x = unit(.5, "cm"),
  legend.key.spacing.y = unit(.05, "cm"),
  legend.background = element_blank(),
  legend.position = "top",
  legend.justification = 0,
  legend.text = element_text(size = 12, hjust = 0),
  legend.title = element_blank(),
  legend.margin = margin(0, 0, 0, 0, unit = "cm"),
  strip.background = element_blank(),
  strip.text = element_text(size = 12, hjust = 0),
  panel.spacing = unit(1, "cm"),
  text = element_text(family = "Futura")
)

# Top panel
require(ggimage)
require(ggh4x)
ggplot() +
  geom_hline(yintercept = 1) +
  geom_point(
    data = deco_points,
    aes(x, y, colour = colour, alpha = alpha),
    shape = 16, size = 2.35
  ) +
  geom_line(
    data = deco_bars,
    aes(x, y, colour = colour, 
        alpha = alpha, group = Replicate),
  ) +
  geom_line(
    data = deco_line,
    aes(x, y, colour = colour)
  ) +
  geom_polygon(
    data = deco_ribbon,
    aes(x, y, fill = fill, alpha = alpha, group = alpha)
  ) +
  geom_image(
    data = deco_image,
    aes(x, y, image = image, alpha = alpha),
    size = .5, by = "height"
  ) +
  scale_alpha_identity() +
  scale_colour_identity() +
  scale_fill_identity() +
  scale_y_continuous(breaks = seq(0, 1.8, 0.6),
                     labels = scales::label_number(accuracy = c(1, rep(0.1, 3)))) +
  facet_grid2(
    Treatment ~ Species, switch = "y",
    strip = strip_nested(text_y = element_text(angle = 0, hjust = 0, vjust = 1))
  ) +
  labs(x = "Detrital age (days)", 
       y = expression("Detrital mass ("*italic("m")*"/"*italic("m")[0]*")")) +
  coord_cartesian(xlim = c(0, 80), ylim = c(0, 1.8), expand = F, clip = "off") +
  mytheme +
  theme(strip.text.x = element_text(face = "italic"))

# Bottom panel
ggplot() +
  geom_polygon(
    data = deco_dens,
    aes(x = x, y = y, fill = fill)
  ) +
  scale_fill_identity() +
  # Ensure same spacing as top panel
  scale_y_continuous(labels = scales::label_number(accuracy = 0.1)) +
  facet_grid2(
    Treatment ~ Species, switch = "y", scales = "free_x",
    strip = strip_nested(text_y = element_text(angle = 0, hjust = 0, vjust = 1))
  ) +
  facetted_pos_scales(
    x = list(
      Species == "Laminaria digitata" ~
        scale_x_continuous(limits = c(0, 6),
                           breaks = seq(0, 6, by = 2),
                           labels = scales::label_math(10^.x),
                           oob = scales::oob_keep),
      Species == "Ecklonia radiata" ~
        scale_x_continuous(limits = c(0, 80),
                           breaks = seq(0, 80, by = 20),
                           oob = scales::oob_keep),
      Species == "Amphibolis griffithii" ~
        scale_x_continuous(limits = c(0, 120),
                           breaks = seq(0, 120, by = 30),
                           oob = scales::oob_keep)
    )
  ) +
  labs(x = "Half-life (days)",
       # Ensure same axis spacing as top panel
       y = expression("Detrital mass ("*italic("m")*"/"*italic("m")[0]*")")) +
  coord_cartesian(expand = F, clip = "off") +
  mytheme +
  # These will be hidden (transparent) but ensure identical spacing
  theme(axis.title.y = element_text(colour = "transparent"),
        axis.text.y = element_text(colour = "transparent"),
        axis.ticks.y = element_line(colour = "transparent"),
        axis.line.y = element_line(colour = "transparent"),
        strip.text.x = element_blank())

# 1.4 Animation ####
# Define enter/exit functions
enter <- function(data){
  data$alpha <- 0
  data
}

exit <- function(data){
  data$alpha <- 0
  data
}

# Tween points
require(tweenr)
deco_points_ani <- bind_rows( 
  tween_state( # Points are arbitrarily paired
    deco_points %>% filter(Treatment == "Prior"), 
    deco_points %>% filter(Treatment == "Live"),
    ease = "cubic-in-out", nframes = 100,
    enter = enter, exit = exit, id = id
  ) %>%
    keep_state(nframes = 50),
  tween_state(
    deco_points %>% filter(Treatment == "Live"), 
    deco_points %>% filter(Treatment == "Dead"),
    ease = "cubic-in-out", nframes = 100,
    enter = enter, exit = exit, id = id
  ) %>%
    keep_state(nframes = 50) %>%
    mutate(.frame = .frame + 1 * 150),
  tween_state(
    deco_points %>% filter(Treatment == "Dead"), 
    deco_points %>% filter(Treatment == "Live"),
    ease = "cubic-in-out", nframes = 100,
    enter = enter, exit = exit, id = id
  ) %>%
    keep_state(nframes = 50) %>%
    mutate(.frame = .frame + 2 * 150),
  tween_state(
    deco_points %>% filter(Treatment == "Live"), 
    deco_points %>% filter(Treatment == "Prior"),
    ease = "cubic-in-out", nframes = 100,
    enter = enter, exit = exit, id = id
  ) %>%
    keep_state(nframes = 50) %>%
    mutate(.frame = .frame + 3 * 150)
) %T>%
  print()

# Tween bars
deco_bars_ani <- bind_rows( 
  tween_state( # Bars are treated the same as points
    deco_bars %>% filter(Treatment == "Prior"), 
    deco_bars %>% filter(Treatment == "Live"),
    ease = "cubic-in-out", nframes = 100,
    enter = enter, exit = exit, id = id
  ) %>%
    keep_state(nframes = 50),
  tween_state(
    deco_bars %>% filter(Treatment == "Live"), 
    deco_bars %>% filter(Treatment == "Dead"),
    ease = "cubic-in-out", nframes = 100,
    enter = enter, exit = exit, id = id
  ) %>%
    keep_state(nframes = 50) %>%
    mutate(.frame = .frame + 1 * 150),
  tween_state(
    deco_bars %>% filter(Treatment == "Dead"), 
    deco_bars %>% filter(Treatment == "Live"),
    ease = "cubic-in-out", nframes = 100,
    enter = enter, exit = exit, id = id
  ) %>%
    keep_state(nframes = 50) %>%
    mutate(.frame = .frame + 2 * 150),
  tween_state(
    deco_bars %>% filter(Treatment == "Live"), 
    deco_bars %>% filter(Treatment == "Prior"),
    ease = "cubic-in-out", nframes = 100,
    enter = enter, exit = exit, id = id
  ) %>%
    keep_state(nframes = 50) %>%
    mutate(.frame = .frame + 3 * 150)
) %T>%
  print()

# Tween lines
require(transformr)
deco_line_ani <- bind_rows(
  tween_path(
    deco_line %>% filter(Treatment == "Prior"), 
    deco_line %>% filter(Treatment == "Live"),
    ease = "cubic-in-out", nframes = 100
  ) %>%
    keep_state(nframes = 50),
  tween_path(
    deco_line %>% filter(Treatment == "Live"), 
    deco_line %>% filter(Treatment == "Dead"),
    ease = "cubic-in-out", nframes = 100
  ) %>%
    keep_state(nframes = 50) %>%
    mutate(.frame = .frame + 1 * 150),
  tween_path(
    deco_line %>% filter(Treatment == "Dead"), 
    deco_line %>% filter(Treatment == "Live"),
    ease = "cubic-in-out", nframes = 100
  ) %>%
    keep_state(nframes = 50) %>%
    mutate(.frame = .frame + 2 * 150),
  tween_path(
    deco_line %>% filter(Treatment == "Live"), 
    deco_line %>% filter(Treatment == "Prior"),
    ease = "cubic-in-out", nframes = 100
  ) %>%
    keep_state(nframes = 50) %>%
    mutate(.frame = .frame + 3 * 150)
) %T>%
  print()

# Tween ribbons
deco_ribbon_ani <- bind_rows(
  tween_path(
    deco_ribbon %>% filter(Treatment == "Prior"),
    deco_ribbon %>% filter(Treatment == "Live"),
    ease = "cubic-in-out", nframes = 100
  ) %>%
    keep_state(nframes = 50),
  tween_path(
    deco_ribbon %>% filter(Treatment == "Live"),
    deco_ribbon %>% filter(Treatment == "Dead"),
    ease = "cubic-in-out", nframes = 100
  ) %>%
    keep_state(nframes = 50) %>%
    mutate(.frame = .frame + 1 * 150),
  tween_path(
    deco_ribbon %>% filter(Treatment == "Dead"),
    deco_ribbon %>% filter(Treatment == "Live"),
    ease = "cubic-in-out", nframes = 100
  ) %>%
    keep_state(nframes = 50) %>%
    mutate(.frame = .frame + 2 * 150),
  tween_path(
    deco_ribbon %>% filter(Treatment == "Live"),
    deco_ribbon %>% filter(Treatment == "Prior"),
    ease = "cubic-in-out", nframes = 100
  ) %>%
    keep_state(nframes = 50) %>%
    mutate(.frame = .frame + 3 * 150)
) %T>%
  print()

# Tween densities
deco_dens_ani <- bind_rows(
  tween_polygon(
    deco_dens %>% filter(Treatment == "Prior"),
    deco_dens %>% filter(Treatment == "Live"),
    ease = "cubic-in-out", nframes = 100
  ) %>%
    keep_state(nframes = 50),
  tween_polygon(
    deco_dens %>% filter(Treatment == "Live"),
    deco_dens %>% filter(Treatment == "Dead"),
    ease = "cubic-in-out", nframes = 100
  ) %>%
    keep_state(nframes = 50) %>%
    mutate(.frame = .frame + 1 * 150),
  tween_polygon(
    deco_dens %>% filter(Treatment == "Dead"),
    deco_dens %>% filter(Treatment == "Live"),
    ease = "cubic-in-out", nframes = 100
  ) %>%
    keep_state(nframes = 50) %>%
    mutate(.frame = .frame + 2 * 150),
  tween_polygon(
    deco_dens %>% filter(Treatment == "Live"),
    deco_dens %>% filter(Treatment == "Prior"),
    ease = "cubic-in-out", nframes = 100
  ) %>%
    keep_state(nframes = 50) %>%
    mutate(.frame = .frame + 3 * 150)
) %T>%
  print()

# Tween illustrations
deco_image_ani <- bind_rows( 
  tween_state(
    deco_image %>% filter(Treatment == "Prior"), 
    deco_image %>% filter(Treatment == "Live"),
    ease = "cubic-in-out", nframes = 100,
    enter = enter, exit = exit
  ) %>%
    keep_state(nframes = 50),
  tween_state(
    deco_image %>% filter(Treatment == "Live"), 
    deco_image %>% filter(Treatment == "Dead"),
    ease = "cubic-in-out", nframes = 100,
    enter = enter, exit = exit
  ) %>%
    keep_state(nframes = 50) %>%
    mutate(.frame = .frame + 1 * 150),
  tween_state(
    deco_image %>% filter(Treatment == "Dead"), 
    deco_image %>% filter(Treatment == "Live"),
    ease = "cubic-in-out", nframes = 100,
    enter = enter, exit = exit
  ) %>%
    keep_state(nframes = 50) %>%
    mutate(.frame = .frame + 2 * 150),
  tween_state(
    deco_image %>% filter(Treatment == "Live"), 
    deco_image %>% filter(Treatment == "Prior"),
    ease = "cubic-in-out", nframes = 100,
    enter = enter, exit = exit
  ) %>%
    keep_state(nframes = 50) %>%
    mutate(.frame = .frame + 3 * 150)
) %T>%
  print()

# 1.5 Animated figures ####
require(gganimate)
require(ggtext)

# Top panel
( ggplot() +
    geom_hline(yintercept = 1) +
    geom_point(
      data = deco_points_ani,
      aes(x, y, colour = colour, alpha = alpha),
      shape = 16, size = 2.35
    ) +
    geom_line(
      data = deco_bars_ani,
      aes(x, y, colour = colour, 
          alpha = alpha, group = Replicate),
    ) +
    geom_line(
      data = deco_line_ani,
      aes(x, y, colour = colour)
    ) +
    geom_polygon(
      data = deco_ribbon_ani,
      aes(x, y, fill = fill, alpha = alpha, group = alpha)
    ) +
    geom_text(
      data = deco_line_ani %>% distinct(Species, Treatment, colour, .frame),
      aes(x = 2.1, y = 1.8, label = Treatment, colour = colour),
      hjust = 0, vjust = 1, size.unit = "pt", size = 12, family = "Futura"
    ) +
    geom_image(
      data = deco_image_ani,
      aes(x, y, image = image, alpha = alpha),
      size = .5, by = "height"
    ) +
    scale_alpha_identity() +
    scale_colour_identity() +
    scale_fill_identity() +
    scale_y_continuous(breaks = seq(0, 1.8, 0.6),
                       labels = scales::label_number(accuracy = c(1, rep(0.1, 3)))) +
    facet_grid2(
      ~ Species, strip = strip_themed(
        text_x = elem_list_text(colour = c("#333b08", "#c3b300", "#4a7518"))
      )
    ) +
    labs(x = "Detrital age (days)", 
         y = "Detrital mass (*m*/*m*<sub><span style='font-size:8.4pt'>0</span></sub>)") +
    coord_cartesian(xlim = c(0, 80), ylim = c(0, 1.8), expand = F, clip = "off") +
    transition_manual(.frame) +
    mytheme +
    theme(
      axis.title.y = element_markdown(), # only specify for y axis
      strip.text.x = element_text(face = "italic")
    ) ) %>%
  animate(
    fps = 25, # optimal gif frame rate (4 centiseconds per frame) with reasonable file size
    duration = 4 * 3, # number of transitions (4) * time per transition (3 s) to set speed
    detail = 2, # 25*4*3 is 1/2 of all frames (4*150), so the skipped frames can add detail
    width = 20, height = 6,
    units = "cm", res = 300,
    renderer = gifski_renderer(),
    device = "ragg_png" # necessary for italic!
  ) %>%
  anim_save(
    filename = "deco_top.gif", 
    path = here("Figures", "Animation")
  )

# Bottom panel
( ggplot() +
    geom_polygon(
      data = deco_dens_ani,
      aes(x = x, y = y, fill = fill)
    ) +
    scale_fill_identity() +
    # Ensure same spacing as top panel
    scale_y_continuous(labels = scales::label_number(accuracy = 0.1)) +
    facet_grid2(~ Species, scales = "free_x") +
    facetted_pos_scales(
      x = list(
        Species == "Laminaria digitata" ~
          scale_x_continuous(limits = c(0, 6),
                             breaks = seq(0, 6, by = 2),
                             labels = scales::label_math(10^.x),
                             oob = scales::oob_keep),
        Species == "Ecklonia radiata" ~
          scale_x_continuous(limits = c(0, 80),
                             breaks = seq(0, 80, by = 20),
                             oob = scales::oob_keep),
        Species == "Amphibolis griffithii" ~
          scale_x_continuous(limits = c(0, 120),
                             breaks = seq(0, 120, by = 30),
                             oob = scales::oob_keep)
      )
    ) +
    labs(
      x = "Half-life (days)",
      # Ensure same axis spacing as top panel
      y = "Detrital mass (*m*/*m*<sub><span style='font-size:8.4pt'>0</span></sub>)"
    ) +
    coord_cartesian(ylim = c(0, .94), expand = F, clip = "off") +
    transition_manual(.frame) +
    mytheme +
    # These will be hidden (transparent) but ensure identical spacing
    theme(
      axis.title.y = element_markdown(colour = "transparent"),
      axis.text.y = element_text(colour = "transparent"),
      axis.ticks.y = element_line(colour = "transparent"),
      axis.line.y = element_line(colour = "transparent"),
      strip.text.x = element_blank()
    ) ) %>%
  animate(
    fps = 25, duration = 4 * 3, detail = 2,
    width = 20, height = 4, units = "cm", res = 300, 
    renderer = gifski_renderer(), device = "ragg_png"
  ) %>%
  anim_save(
    filename = "deco_bottom.gif", 
    path = here("Figures", "Animation")
  )

# 2. Meta-analysis ####
# 2.1 Load data ####
set.seed(100)
meta <- here("Decomposition", "Decomposition_Meta.csv") %>% 
  read_csv(col_types = list("f", "c", "f", "f", "f", "f", "f")) %>%
  # Replace 0 with small constant within measurement error
  # because the model is undefined for y = 0
  mutate(Ratio_mean = if_else(Ratio_mean == 0, 1e-5, Ratio_mean)) %>%
  rowwise() %>%
  mutate(Ratio = if( !is.na(Ratio_sd) & !is.na(Ratio_n) ) {
    list(
      rbetapr(
        Ratio_n ,
        Ratio_mean * ( 1 + Ratio_mean * (1 + Ratio_mean) / Ratio_sd^2 ) , 
        2 + Ratio_mean * (1 + Ratio_mean) / Ratio_sd^2
      )
    )
  } else {
    list( Ratio_mean )
  }) %>%
  unnest(Ratio) %T>%
  print()

meta_prediction_global <- here("Decomposition", "RDS", "meta_prediction_global.rds") %>%
  read_rds() %T>%
  print()

meta_prediction_experiment <- here("Decomposition", "RDS", "meta_prediction_experiment.rds") %>%
  read_rds() %T>%
  print()

meta_prediction <- bind_rows(
    meta_prediction_global %>%
      filter(Condition != "Prior") %>% # Remove Prior here to avoid duplication
      select(starts_with("."), Day, Condition, 
             starts_with("r_mu"), starts_with("k")) %>%
      mutate(Group = "Global" %>% fct()),
    meta_prediction_experiment %>%
      rename(Group = Experiment) %>%
      select(!Species)
  ) %>%
  mutate( # Ensure Global is plotted last
    Group = Group %>% fct_relevel("Global", after = Inf) 
  ) %>% 
  arrange(Group) %T>%
  print()

meta_k_prior_posterior_global <- here("Decomposition", "RDS", "meta_k_prior_posterior_global.rds") %>%
  read_rds() %T>%
  print()

meta_k_prior_posterior_experiment <- here("Decomposition", "RDS", "meta_k_prior_posterior_experiment.rds") %>%
  read_rds() %T>%
  print()

meta_posterior <- bind_rows(
    meta_k_prior_posterior_global %>%
      filter(Condition != "Prior") %>% # Remove Prior here to avoid duplication
      mutate(Group = "Global" %>% fct()) %>%
      select(!contains("sigma")),
    meta_k_prior_posterior_experiment %>%
      rename(Group = Experiment) %>%
      select(!Species)
  ) %>%
  mutate( # Ensure Global is plotted last
    Group = Group %>% fct_relevel("Global", after = Inf),
    t0.5 = log(2) / k # Calculate half-life (days)
  ) %>% 
  arrange(Group) %T>% 
  print()

# Remove unneeded objects
rm(
  meta_prediction_global, meta_prediction_experiment,
  meta_k_prior_posterior_global, meta_k_prior_posterior_experiment
)

# 2.2 Aesthetics ####
# Data points
meta_points <- meta %>%
  filter(Day != 0) %>%
  arrange(Condition, Day, Ratio_mean) %>% # Sort so points don't have to move far
  mutate(
    alpha = 0.05, # Baseline transparency
    colour = "#a29400"
  ) %>%
  rename(x = Day, y = Ratio_mean) %>% # Rename to x and y for consistency
  select(Condition, x, y, alpha, colour) %T>% # Select relevant variables
  print()

# Lines
meta_line <- meta_prediction %>%
  filter(.width == .5) %>% # no ribbons are plotted so only one is needed
  select(Group, Condition, Day, r_mu) %>%
  rename(x = Day, y = r_mu) %>%
  mutate(
    alpha = if_else(
      Condition == "Prior" | Group == "Global", 1, 0.4
    ),
    colour = case_when(
      Condition == "Prior" ~ "#b5b8ba",
      Condition != "Prior" & Group == "Global" ~ "#000000",
      Condition != "Prior" & Group != "Global" ~ "#a29400"
    ),
    # Match Prior and Global IDs and Live and Dead experiments for animation
    id = case_when(
      Group == "Global" ~ 1L, # 1L matches the ID assigned to Prior
      # 100L is chosen arbitrarily because I know Dead is listed after live
      Condition == "Dead" & Group != "Global" ~ Group %>% as.integer() -100L,
      TRUE ~ Group %>% as.integer()
    )
  ) %T>%
  print()

# Check grouping
meta_line %>% 
  count(Group, Condition, id) %>% 
  print(n = Inf)

# Densities
meta_dens <- meta_posterior %>%
  group_by(Group, Condition) %>% 
  reframe( # n = 2^10 blows up R at the animation stage
    x = c(-2, density(log10(t0.5), n = 2^9, from = -2, to = 6, bw = 8 * 0.01)$x, 6),
    y = c(0, density(log10(t0.5), n = 2^9, from = -2, to = 6, bw = 8 * 0.01)$y, 0)
  ) %>%
  mutate(
    y = y * 0.2 / ( sum(y) * ( x[3] - x[2] ) ),
    .by = c(Group, Condition)
  ) %>%
  mutate(
    alpha = if_else(
      Condition == "Prior" | Group == "Global", 1, 0.4
    ),
    colour = case_when( # I am plotting densities as lines, so no fill
      Condition == "Prior" ~ "#b5b8ba",
      Condition != "Prior" & Group == "Global" ~ "#000000",
      Condition != "Prior" & Group != "Global" ~ "#a29400"
    ),
    # Match Prior and Global IDs and Live and Dead experiments for animation
    id = case_when(
      Group == "Global" ~ 1L, # 1L matches the ID assigned to Prior
      # 100L is chosen arbitrarily because I know Dead is listed after live
      Condition == "Dead" & Group != "Global" ~ Group %>% as.integer() -100L,
      TRUE ~ Group %>% as.integer()
    )
  ) %T>%
  print()

# Check grouping
meta_dens %>% 
  count(Group, Condition, id) %>% 
  print(n = Inf)

# Text
meta_text <- meta_prediction %>%
  distinct(Condition) %>%
  mutate(
    label = Condition %>% as.character(),
    colour = if_else(
      Condition == "Prior", "#b5b8ba", "#a29400"
    ),
    x = 200, y = 2
  ) %T>%
  print()

# 2.3 Static figures ####
# Top panel
ggplot() +
  geom_hline(yintercept = 1) +
  # geom_point( # Looks cleaner without points
  #   data = meta_points,
  #   aes(x, y, colour = colour, alpha = alpha),
  #   shape = 16, size = 2.35
  # ) +
  geom_line(
    data = meta_line, # don't use group = id
    aes(x, y, colour = colour, alpha = alpha, group = Group)
  ) +
  geom_text(
    data = meta_text,
    aes(x, y, label = label, colour = colour),
    hjust = 1, vjust = 1, size.unit = "pt", size = 12, family = "Futura"
  ) +
  scale_colour_identity() +
  scale_alpha_identity() +
  scale_y_continuous(breaks = seq(0, 2, 1)) +
  facet_grid2(
    rows = vars(Condition), switch = "y",
    strip = strip_nested(text_y = element_text(angle = 0, hjust = 0, vjust = 1))
  ) +
  labs(x = "Detrital age (days)", 
       y = expression("Detrital mass ("*italic("m")*"/"*italic("m")[0]*")")) +
  coord_cartesian(xlim = c(0, 200), ylim = c(0, 2), expand = F, clip = "off") +
  mytheme

# Bottom panel
ggplot() +
  geom_line(
    data = meta_dens,
    aes(10^x, y, colour = colour, alpha = alpha, group = Group)
  ) +
  scale_colour_identity() +
  scale_alpha_identity() +
  scale_x_log10(label = scales::label_log()) +
  # Ensure same spacing as top panel
  scale_y_continuous(labels = scales::label_number(accuracy = 1)) +
  facet_grid2(
    rows = vars(Condition), switch = "y", scales = "free_x",
    strip = strip_nested(text_y = element_text(angle = 0, hjust = 0, vjust = 1))
  ) +
  labs(x = "Half-life (days)",
       # Ensure same axis spacing as top panel
       y = expression("Detrital mass ("*italic("m")*"/"*italic("m")[0]*")")) +
  coord_cartesian(xlim = c(10^-2, 10^6), ylim = c(0, .9), expand = F, clip = "off") +
  mytheme +
  # These will be hidden (transparent) but ensure identical spacing
  theme(axis.title.y = element_text(colour = "transparent"),
        axis.text.y = element_text(colour = "transparent"),
        axis.ticks.y = element_line(colour = "transparent"),
        axis.line.y = element_line(colour = "transparent"))

# 2.4 Animation ####
# Tween lines
meta_line_ani <- bind_rows(
  tween_path(
    meta_line %>% filter(Condition == "Prior"), 
    meta_line %>% filter(Condition == "Live"),
    ease = "cubic-in-out", nframes = 100,
    enter = enter, exit = exit, id = id
  ) %>%
    keep_state(nframes = 50),
  tween_path(
    meta_line %>% filter(Condition == "Live"), 
    meta_line %>% filter(Condition == "Dead"),
    ease = "cubic-in-out", nframes = 100,
    enter = enter, exit = exit, id = id
  ) %>%
    keep_state(nframes = 50) %>%
    mutate(.frame = .frame + 1 * 150),
  tween_path(
    meta_line %>% filter(Condition == "Dead"), 
    meta_line %>% filter(Condition == "Live"),
    ease = "cubic-in-out", nframes = 100,
    enter = enter, exit = exit, id = id
  ) %>%
    keep_state(nframes = 50) %>%
    mutate(.frame = .frame + 2 * 150),
  tween_path(
    meta_line %>% filter(Condition == "Live"), 
    meta_line %>% filter(Condition == "Prior"),
    ease = "cubic-in-out", nframes = 100,
    enter = enter, exit = exit, id = id
  ) %>%
    keep_state(nframes = 50) %>%
    mutate(.frame = .frame + 3 * 150)
) %T>%
  print()

# Tween densities
meta_dens_ani <- bind_rows(
  tween_path( # tween_path() because densities are lines here
    meta_dens %>% filter(Condition == "Prior"),
    meta_dens %>% filter(Condition == "Live"),
    ease = "cubic-in-out", nframes = 100,
    enter = enter, exit = exit, id = id
  ) %>%
    keep_state(nframes = 50),
  tween_path(
    meta_dens %>% filter(Condition == "Live"),
    meta_dens %>% filter(Condition == "Dead"),
    ease = "cubic-in-out", nframes = 100,
    enter = enter, exit = exit, id = id
  ) %>%
    keep_state(nframes = 50) %>%
    mutate(.frame = .frame + 1 * 150),
  tween_path(
    meta_dens %>% filter(Condition == "Dead"),
    meta_dens %>% filter(Condition == "Live"),
    ease = "cubic-in-out", nframes = 100,
    enter = enter, exit = exit, id = id
  ) %>%
    keep_state(nframes = 50) %>%
    mutate(.frame = .frame + 2 * 150),
  tween_path(
    meta_dens %>% filter(Condition == "Live"),
    meta_dens %>% filter(Condition == "Prior"),
    ease = "cubic-in-out", nframes = 100,
    enter = enter, exit = exit, id = id
  ) %>%
    keep_state(nframes = 50) %>%
    mutate(.frame = .frame + 3 * 150)
) %T>%
  print()

# Tween text
meta_text_ani <-  bind_rows(
  tween_state(
    meta_text %>% filter(Condition == "Prior"),
    meta_text %>% filter(Condition == "Live"),
    ease = "cubic-in-out", nframes = 100
  ) %>%
    keep_state(nframes = 50),
  tween_state(
    meta_text %>% filter(Condition == "Live"),
    meta_text %>% filter(Condition == "Dead"),
    ease = "cubic-in-out", nframes = 100
  ) %>%
    keep_state(nframes = 50) %>%
    mutate(.frame = .frame + 1 * 150),
  tween_state(
    meta_text %>% filter(Condition == "Dead"),
    meta_text %>% filter(Condition == "Live"),
    ease = "cubic-in-out", nframes = 100
  ) %>%
    keep_state(nframes = 50) %>%
    mutate(.frame = .frame + 2 * 150),
  tween_state(
    meta_text %>% filter(Condition == "Live"),
    meta_text %>% filter(Condition == "Prior"),
    ease = "cubic-in-out", nframes = 100
  ) %>%
    keep_state(nframes = 50) %>%
    mutate(.frame = .frame + 3 * 150)
) %T>%
  print()

# 2.5 Animated figures ####
# Top panel
( ggplot() +
    geom_hline(yintercept = 1) +
    # Two geoms is the only way to ensure that Global is always plotted on top
    geom_line(
      data = meta_line_ani %>% filter(!Group %in% c("Prior", "Global")),
      aes(x, y, colour = colour, alpha = alpha, group = Group)
    ) +
    geom_line(
      data = meta_line_ani %>% filter(Group %in% c("Prior", "Global")),
      aes(x, y, colour = colour, alpha = alpha, group = Group)
    ) +
    geom_text(
      data = meta_text_ani,
      aes(x, y, label = label, colour = colour),
      hjust = 1, vjust = 1, size.unit = "pt", 
      size = 12, family = "Futura"
    ) +
    scale_alpha_identity() +
    scale_colour_identity() +
    scale_y_continuous(breaks = seq(0, 2, 1)) +
    labs(x = "Detrital age (days)", 
         y = "Detrital mass (*m*/*m*<sub><span style='font-size:8.4pt'>0</span></sub>)") +
    coord_cartesian(xlim = c(0, 200), ylim = c(0, 2), expand = F, clip = "off") +
    transition_manual(.frame) +
    mytheme +
    theme(
      axis.title.y = element_markdown() # only specify for y axis
    ) ) %>%
  animate(
    fps = 25, duration = 4 * 3, detail = 2,
    width = 20, height = 6, units = "cm", res = 300,
    renderer = gifski_renderer(), device = "ragg_png"
  ) %>%
  anim_save(
    filename = "meta_top.gif", 
    path = here("Figures", "Animation")
  )

# Bottom panel
( ggplot() +
    geom_line(
      data = meta_dens_ani %>% filter(!Group %in% c("Prior", "Global")),
      aes(10^x, y, colour = colour, alpha = alpha, group = Group)
    ) +
    geom_line(
      data = meta_dens_ani %>% filter(Group %in% c("Prior", "Global")),
      aes(10^x, y, colour = colour, alpha = alpha, group = Group)
    ) +
    scale_colour_identity() +
    scale_alpha_identity() +
    scale_x_log10(label = scales::label_log()) +
    # Ensure same spacing as top panel
    scale_y_continuous(labels = scales::label_number(accuracy = 1)) +
    labs(
      x = "Half-life (days)",
      # Ensure same axis spacing as top panel
      y = "Detrital mass (*m*/*m*<sub><span style='font-size:8.4pt'>0</span></sub>)"
    ) +
    coord_cartesian(xlim = c(10^-2, 10^6), ylim = c(0, .9), expand = F, clip = "off") +
    transition_manual(.frame) +
    mytheme +
    # These will be hidden (transparent) but ensure identical spacing
    theme(
      axis.title.y = element_markdown(colour = "transparent"),
      axis.text.y = element_text(colour = "transparent"),
      axis.ticks.y = element_line(colour = "transparent"),
      axis.line.y = element_line(colour = "transparent")
    ) ) %>%
  animate(
    fps = 25, duration = 4 * 3, detail = 2,
    width = 20, height = 4, units = "cm", res = 300, 
    renderer = gifski_renderer(), device = "ragg_png"
  ) %>%
  anim_save(
    filename = "meta_bottom.gif", 
    path = here("Figures", "Animation")
  )