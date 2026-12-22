plot_joint_response <- function(data, ..., draws=NULL) {
  terms <- names(rlang::enquos(..., .named=TRUE))
  data <- joint_probabilities(data, ...)
  K <- max(data$confidence)
  
  p <- data |>
    ungroup() |>
    mutate(across(stimulus:joint_response, factor)) |>
    ggplot(aes(x = joint_response, y = p, group = stimulus, fill = stimulus)) +
    geom_col(position = position_dodge(.925)) +
    scale_x_discrete(
      labels = c('Confident\n"0"', rep('', K - 2), 'Guess\n"0"',
        'Guess\n"1"', rep('', K - 2), 'Confident\n"1"')
    ) +
    scale_y_continuous(expand = expansion(mult = c(0, .1))) +
    scale_fill_discrete('Stimulus') +
    theme_classic(18, paper = alpha('white', 0)) +
    theme(
      axis.title = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line.y = element_blank()
    )

  if (!is.null(draws)) {
    draws <- draws |> mutate(stimulus=factor(stimulus))
    p <- p +
      stat_pointinterval(aes(y=.epred), data=draws, .width=.95,
        position=position_dodge(.925))
  }
  
  if (length(terms) == 0) {
    p
  } else {
    p + facet_grid(as.formula(paste0(stringr::str_c(terms, sep='+'), ' ~ .')),
      labeller=label_both)
  }
}

plot_confidence <- function(data, ...) {
  terms <- names(rlang::enquos(..., .named=TRUE))
  
  p <- data |>
    type2_probabilities(..., by_stimulus = TRUE, by_response = TRUE) |>
    ungroup() |>
    mutate(correct = factor(as.numeric(stimulus == response))) |>
    ggplot(aes(x = confidence, y = p, group = correct, fill = correct)) +
    geom_col(position = position_dodge(.925)) +
    scale_y_continuous(expand = expansion(mult = c(0, .1))) +
    xlab('Confidence') +
    scale_fill_discrete('Correct') +
    theme_classic(18, paper = alpha('white', 0)) +
    theme(
      axis.title.y = element_blank(), 
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line.y = element_blank()
    )
  
  if (length(terms) == 0) {
    p
  } else {
    p + facet_grid(as.formula(paste0(stringr::str_c(terms, sep='+'), ' ~ .')),
      labeller=label_both)
  }
}

plot_roc1 <- function(data, ..., bounds = TRUE, draws = NULL) {
  terms <- names(rlang::enquos(..., .named = TRUE))
  data <- roc1(data, ..., bounds = bounds)

  if (length(terms) == 0) {
    p <- ggplot(data, aes(x = p_fa, y = p_hit))
  } else {
    p <- ggplot(data, aes(x = p_fa, y = p_hit,
      color = !!rlang::data_sym(first(terms)),
      group = interaction(!!!rlang::data_syms(terms))))
  }

  p <- p + geom_abline(intercept = 0, slope = 1, linetype = 'dashed') +
    geom_path() +
    geom_point() +
    coord_fixed(xlim = c(0, 1), ylim = c(0, 1)) +
    xlab('P(Hit)') + ylab('P(False Alarm)') +
    theme_bw(18, paper = alpha('white', 0)) +
    theme(panel.grid = element_blank())

  if (!is.null(draws)) {
    draws <- draws |> median_qi(p_hit, p_fa)
    p <- p +
      geom_line(aes(x = p_fa, y = p_hit), data = draws, linetype = 'dotted', alpha = .5) +
      geom_errorbar(
        aes(x = p_fa, xmin = p_fa.lower, xmax = p_fa.upper, y = p_hit),
        data = draws, width = 0, alpha = .5
      ) +
      geom_errorbar(
        aes(x = p_fa, y = p_hit, ymin = p_hit.lower, ymax = p_hit.upper),
        data = draws, width = 0, alpha = .5
      )
  }

  p
}

plot_roc2 <- function(data, ..., bounds = TRUE, by_response = FALSE, draws=NULL) {
  terms <- names(rlang::enquos(..., .named=TRUE))
  p <- NULL
  data <- roc2(data, ..., bounds = bounds, by_response = by_response)

  if (length(terms) == 0) {
    p <- ggplot(data, aes(x=p_fa2, y=p_hit2))
  } else {
    p <- ggplot(data, aes(x=p_fa2, y=p_hit2,
      color=!!rlang::data_sym(first(terms)),
      group=interaction(!!!rlang::data_syms(terms))))
  }

  p <- p + geom_point() +
    geom_abline(intercept=0, slope=1, linetype='dotted') +
    geom_path() +
    coord_fixed(xlim=c(0, 1), ylim=c(0, 1), expand=FALSE) +
    xlab('P(Confidence ≥ k | Incorrect)') + ylab('P(Confidence ≥ k | Correct)') +
    theme_bw(18, paper=alpha('white', 0)) +
    theme(panel.grid=element_blank())

  if (!is.null(draws)) {
    if (by_response) {
      draws <- draws |> median_qi(p_hit2, p_fa2)
    } else {
      draws <- draws |>
        group_by(.row, ..., .draw, confidence) |>
        summarize(p_hit2=mean(p_hit2), p_fa2=mean(p_fa2)) |>
        group_by(.row, ..., confidence) |>
        median_qi(p_hit2, p_fa2)
    }
    p <- p +
      geom_line(aes(x=p_fa2, y=p_hit2), data=draws, linetype='dashed', alpha=.5) +
      geom_errorbar(aes(x=p_fa2, xmin=p_fa2.lower, xmax=p_fa2.upper, y=p_hit2),
        data=draws, width=0, alpha=.5) +
      geom_errorbar(aes(x=p_fa2, y=p_hit2, ymin=p_hit2.lower, ymax=p_hit2.upper),
        data=draws, width=0, alpha=.5)
  }

  p
}



resimulate <- function(data) {
  data |>
    group_by(participant) |>
    slice(1) |>
    select(participant, dprime:meta_c2_1) |>
    mutate(
      log_M = log(M),
      c2_0_diff = map2(c, meta_c2_0, ~ -diff(c(.x, .y))),
      c2_1_diff = map2(c, meta_c2_1, ~ diff(c(.x, .y))),
      N_trials = 50,
      data = pmap(list(N_trials, dprime, c, log_M, c2_0_diff, c2_1_diff), sim_metad)
    ) |> 
    select(participant, data) |>
    unnest(data)
}
