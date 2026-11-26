// Mistura de normais de George e McCulloch com reduce_sum.
functions {
  // start e end ligam o bloco de respostas às linhas correspondentes de X.
  real observation_block_lpdf(array[] real y_slice, int start, int end,
                              matrix X, real alpha, vector beta, real sigma_Y) {
    return normal_lupdf(y_slice | alpha + X[start:end] * beta, sigma_Y);
  }

  // Log-densidades de beta[j] sob a normal estreita (coluna 1) e a larga (coluna 2).
  matrix coefficient_log_densities(vector beta, array[] real tau, array[] real c) {
    int P = num_elements(beta);
    matrix[P, 2] log_dens;

    for (j in 1:P) {
      log_dens[j, 1] = normal_lpdf(beta[j] | 0, tau[j]);
      log_dens[j, 2] = normal_lpdf(beta[j] | 0, c[j] * tau[j]);
    }
    return log_dens;
  }

  // log_sums[j + 1, m + 1] guarda, em escala log, a soma das densidades conjuntas
  // dos primeiros j coeficientes sobre as configurações com m inclusões.
  matrix log_density_sums_by_size(matrix log_dens) {
    int P = rows(log_dens);
    matrix[P + 1, P + 1] log_sums = rep_matrix(negative_infinity(), P + 1, P + 1);

    log_sums[1, 1] = 0;  // Sem coeficientes, o produto vazio vale 1.
    for (j in 1:P) {
      log_sums[j + 1, 1] = log_sums[j, 1] + log_dens[j, 1];
      for (m in 1:j) {
        // Para chegar a m inclusões, exclui j a partir de m ou inclui j a partir de m - 1.
        real exclude_j = log_sums[j, m + 1] + log_dens[j, 1];
        real include_j = log_sums[j, m] + log_dens[j, 2];
        log_sums[j + 1, m + 1] = log_sum_exp(exclude_j, include_j);
      }
    }
    return log_sums;
  }

  real coefficient_mixture_lpdf(vector beta, array[] real tau, array[] real c,
                                int prior_type, vector q,
                                vector log_model_prior_by_size) {
    int P = num_elements(beta);
    matrix[P, 2] log_dens = coefficient_log_densities(beta, tau, c);
    real log_prior = 0;

    if (prior_type == 3) {
      matrix[P + 1, P + 1] log_sums = log_density_sums_by_size(log_dens);
      // Pondera cada soma pela massa de um subconjunto daquele tamanho.
      return log_sum_exp(log_sums[P + 1]' + log_model_prior_by_size);
    }

    // Nas outras prioris, a mistura se separa por coeficiente.
    for (j in 1:P) {
      log_prior += log_mix(q[j], log_dens[j, 2], log_dens[j, 1]);
    }
    return log_prior;
  }

  // Probabilidades de excluir e incluir j, dadas m inclusões entre os primeiros j.
  matrix indicator_prob_given_size(int j, matrix log_dens, matrix log_sums) {
    matrix[j + 1, 2] prob;

    prob[1] = [1, 0];      // Se m = 0, exclui j.
    prob[j + 1] = [0, 1];  // Se m = j, inclui j.
    for (m in 1:(j - 1)) {
      real exclude_j = log_sums[j, m + 1] + log_dens[j, 1];
      real include_j = log_sums[j, m] + log_dens[j, 2];
      prob[m + 1] = softmax([exclude_j, include_j]')';
    }
    return prob;
  }
}

data {
  int<lower=0> N;
  int<lower=0> P;
  matrix[N, P] X;
  vector[N] Y;
  int<lower=1> grainsize;  // Com 1, o Stan escolhe o tamanho dos blocos.

  array[P] real<lower=0> tau;  // Desvio-padrão da normal estreita.
  array[P] real<lower=0> c;    // A normal larga tem desvio-padrão c[j] * tau[j].

  // 1 = independente, 2 = uniforme sobre os modelos, 3 = por tamanho.
  int<lower=1, upper=3> prior_type;
  int<lower=0, upper=P + 1> n_prior_values;
  // Use um vetor vazio para a priori padrão do tipo escolhido.
  // Passe um q comum ou P valores na independente, ou P + 1 pesos na priori por tamanho.
  vector<lower=0, upper=1>[n_prior_values] prior_values;
}

transformed data {
  array[N] real y = to_array_1d(Y);
  vector[P] q = rep_vector(0.5, P);  // Inclusão marginal a priori de cada preditor.
  vector[P + 1] log_model_prior_by_size = rep_vector(0, P + 1);

  if (prior_type == 1) {
    if (n_prior_values == 0) {
      // Com P > 0, este q dá probabilidade 1/2 ao modelo vazio.
      q = rep_vector(-expm1(-log(2.0) / max(P, 1)), P);
    } else if (n_prior_values == 1) {
      q = rep_vector(prior_values[1], P);
    } else if (n_prior_values == P) {
      q = prior_values;
    } else {
      reject("The independent prior takes one probability or one per predictor.");
    }
  } else if (prior_type == 2) {
    // Com q = 1/2, cada subconjunto tem probabilidade 2^(-P).
    if (n_prior_values > 0) {
      reject("The uniform prior takes no custom probabilities.");
    }
  } else {
    // w[m + 1] é a massa total dos subconjuntos de tamanho m.
    vector[P + 1] w = rep_vector(1.0 / (P + 1), P + 1);
    real expected_size = 0;
    if (n_prior_values > 0) {
      real total = sum(prior_values);
      if (n_prior_values != P + 1 || abs(total - 1) > 1e-8) {
        reject("The size prior takes P + 1 probabilities that sum to one.");
      }
      w = prior_values / total;
    }

    // Divide a massa de cada tamanho igualmente entre seus subconjuntos.
    for (m in 0:P) {
      log_model_prior_by_size[m + 1] = log(w[m + 1]) - lchoose(P, m);
      expected_size += m * w[m + 1];
    }
    // Por simetria, q[j] é o tamanho esperado dividido por P.
    q = rep_vector(expected_size / max(P, 1), P);
  }
}

parameters {
  real alpha;
  vector[P] beta;
  real<lower=0> sigma_Y;
}

model {
  alpha ~ normal(0, 10);
  beta ~ coefficient_mixture(tau, c, prior_type, q, log_model_prior_by_size);
  sigma_Y ~ cauchy(0, 2.5);

  // A verossimilhança usa todos os coeficientes beta. gamma entra na priori.
  target += reduce_sum(observation_block_lupdf, y, grainsize, X, alpha, beta, sigma_Y);
}

generated quantities {
  vector[P] prior_inclusion = q;
  array[P] int<lower=0, upper=1> gamma;

  // Probabilidades condicionais de exclusão (coluna 1) e inclusão (coluna 2).
  matrix[P, 2] gamma_prob;

  {
    matrix[P, 2] log_dens = coefficient_log_densities(beta, tau, c);
    if (prior_type == 3) {
      matrix[P + 1, P + 1] log_sums = log_density_sums_by_size(log_dens);
      vector[P + 1] size_prob = softmax(log_sums[P + 1]' + log_model_prior_by_size);
      int drawn_size = categorical_rng(size_prob) - 1;

      // Vai de trás para frente. size_prob é a distribuição do tamanho entre os j restantes.
      for (step in 1:P) {
        int j = P - step + 1;
        matrix[j + 1, 2] given_size = indicator_prob_given_size(j, log_dens, log_sums);
        vector[j] previous_size_prob;

        // Para gamma_prob, faz a média sobre os tamanhos. Para gamma, usa o tamanho sorteado.
        gamma_prob[j] = size_prob[1:(j + 1)]' * given_size;
        gamma[j] = categorical_rng(given_size[drawn_size + 1]') - 1;
        drawn_size -= gamma[j];

        // Ao retirar j, a nova distribuição conta só as inclusões entre os j - 1 restantes.
        for (m in 0:(j - 1)) {
          previous_size_prob[m + 1] = size_prob[m + 1] * given_size[m + 1, 1]
                                      + size_prob[m + 2] * given_size[m + 2, 2];
        }
        size_prob[1:j] = previous_size_prob;
      }
    } else {
      for (j in 1:P) {
        vector[2] log_weights = [log1m(q[j]) + log_dens[j, 1],
                                 log(q[j]) + log_dens[j, 2]]';
        gamma_prob[j] = softmax(log_weights)';
        gamma[j] = bernoulli_rng(gamma_prob[j, 2]);
      }
    }
  }
}
