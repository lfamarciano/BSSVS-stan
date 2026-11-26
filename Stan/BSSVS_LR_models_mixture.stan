// Mistura de modelos de Kuo e Mallick.
data {
  int<lower=0> N;
  int<lower=0> P;
  matrix[N, P] X;
  vector[N] Y;
  int<lower=1> K;
  // A linha k indica quais preditores pertencem ao subconjunto k.
  array[K, P] int<lower=0, upper=1> indicators;

  // 1 = independente, 2 = uniforme sobre os modelos, 3 = por tamanho.
  int<lower=1, upper=3> prior_type;
  int<lower=0, upper=P + 1> n_prior_values;
  // Use um vetor vazio para a priori padrão do tipo escolhido.
  // Passe um q comum ou P valores na independente, ou P + 1 pesos na priori por tamanho.
  vector<lower=0, upper=1>[n_prior_values] prior_values;
}

transformed data {
  vector[P] q = rep_vector(0.5, P);  // Inclusão marginal a priori de cada preditor.
  vector[P + 1] log_model_prior_by_size = rep_vector(0, P + 1);
  vector[K] log_model_prior;
  array[K] vector[P] model_mask;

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

  for (k in 1:K) {
    model_mask[k] = to_vector(indicators[k]);
    if (prior_type == 3) {
      log_model_prior[k] = log_model_prior_by_size[sum(indicators[k]) + 1];
    } else {
      log_model_prior[k] = bernoulli_lpmf(indicators[k] | q);
    }
  }
}

parameters {
  real alpha;
  vector[P] beta;
  real<lower=0> sigma_Y;
}

transformed parameters {
  // lp[k] soma a log-priori do subconjunto k à sua log-verossimilhança.
  vector[K] lp;
  for (k in 1:K) {
    vector[P] beta_k = beta .* model_mask[k];
    real log_likelihood = normal_lpdf(Y | alpha + X * beta_k, sigma_Y);
    lp[k] = log_model_prior[k] + log_likelihood;
  }
}

model {
  alpha ~ normal(0, 10);
  beta ~ normal(0, 5);
  sigma_Y ~ cauchy(0, 2.5);

  // O mesmo subconjunto vale para todas as observações.
  target += log_sum_exp(lp);
}

generated quantities {
  vector[P] prior_inclusion = q;

  // Probabilidades condicionais de exclusão (coluna 1) e inclusão (coluna 2).
  matrix[P, 2] gamma_prob = rep_matrix(0, P, 2);
  int model_index;  // Linha de indicators sorteada nesta iteração.

  {
    vector[K] model_prob = softmax(lp);
    model_index = categorical_rng(model_prob);

    // Soma as probabilidades dos subconjuntos conforme excluam ou incluam j.
    for (k in 1:K) {
      for (j in 1:P) {
        gamma_prob[j, indicators[k, j] + 1] += model_prob[k];
      }
    }
  }
}
