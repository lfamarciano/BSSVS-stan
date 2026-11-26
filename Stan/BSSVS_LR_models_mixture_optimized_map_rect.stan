// Mistura de modelos de Kuo e Mallick com map_rect.
functions {
  int n_weight_terms(int P) {
    return P + (P * (P + 1)) %/% 2;
  }

  vector block_log_weights(vector shared, data array[] real packed,
                           data array[] int sizes) {
    int P = sizes[1];
    int count = sizes[2];
    int header_size = 3 + 2 * P;
    int prior_end = header_size + count;
    real alpha = shared[1];
    real sigma_Y = shared[2];
    // O cabeçalho guarda N, sum(Y), sum(Y^2), X'Y e X'1.
    real N = packed[1];
    real log_normalizer = -0.5 * N * log(2 * pi()) - N * log(sigma_Y);
    vector[count] sse = rep_vector(
      packed[3] - 2 * alpha * packed[2] + N * square(alpha), count
    );

    if (P > 0) {
      int n_terms = n_weight_terms(P);
      vector[P] beta = tail(shared, P);
      vector[P] xty = to_vector(packed[4:(3 + P)]);
      vector[P] xt1 = to_vector(packed[(4 + P):header_size]);
      matrix[count, n_terms] weights = to_matrix(
        to_vector(packed[(prior_end + 1):(prior_end + count * n_terms)]), count, n_terms);
      vector[n_terms] terms;
      int term = P + 1;

      // Primeiro os termos lineares em beta, depois os produtos beta[i] * beta[j].
      terms[1:P] = 2 * beta .* (alpha * xt1 - xty);
      for (i in 1:P) {
        for (j in i:P) {
          terms[term] = beta[i] * beta[j];
          term += 1;
        }
      }
      // Calcula os termos dos resíduos para todos os subconjuntos do bloco.
      sse += weights * terms;
    }
    return to_vector(packed[(header_size + 1):prior_end])
           + log_normalizer - sse / (2 * square(sigma_Y));
  }

  vector model_block(vector shared, vector job, data array[] real packed,
                     data array[] int sizes) {
    // Um bloco sem massa contribui com -infinito na escala log.
    if (sizes[3] == 0)
      return [negative_infinity()]';
    return [log_sum_exp(block_log_weights(shared, packed, sizes))]';
  }
}

data {
  int<lower=0> N;
  int<lower=0> P;
  matrix[N, P] X;
  vector[N] Y;
  int<lower=1> K;
  int<lower=1> n_model_blocks;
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

  // Termos da soma de quadrados dos resíduos que só dependem de X e Y.
  real y_sum = sum(Y);
  real y_sq_sum = dot_self(Y);
  vector[P] xty = X' * Y;
  vector[P] xt1 = X' * rep_vector(1.0, N);
  matrix[P, P] xtx = crossprod(X);
  int n_blocks = min(n_model_blocks, K);
  int block_capacity = (K - 1) %/% n_blocks + 1;
  int n_terms = n_weight_terms(P);
  array[n_blocks] vector[0] jobs;
  // Cada linha guarda P, o número de subconjuntos e se há massa a priori no bloco.
  array[n_blocks, 3] int block_sizes;
  vector[3 + 2 * P] header = append_row([N, y_sum, y_sq_sum]', append_row(xty, xt1));
  int packed_size = num_elements(header) + block_capacity * (1 + n_terms);
  array[n_blocks, packed_size] real block_data;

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
    if (prior_type == 3) {
      log_model_prior[k] = log_model_prior_by_size[sum(indicators[k]) + 1];
    } else {
      log_model_prior[k] = bernoulli_lpmf(indicators[k] | q);
    }
  }

  // Empacota o cabeçalho, as log-prioris e os pesos em ordem de coluna.
  // Preenche os blocos menores com zeros para que todos tenham o mesmo comprimento.
  for (b in 1:n_blocks) {
    int count = K %/% n_blocks + (b <= K % n_blocks);
    int first = 1 + (b - 1) * (K %/% n_blocks) + min(b - 1, K % n_blocks);
    int last = first + count - 1;
    int prior_end = num_elements(header) + count;
    vector[count] log_prior = log_model_prior[first:last];

    jobs[b] = rep_vector(0, 0);
    block_sizes[b] = {P, count, max(log_prior) > negative_infinity()};
    block_data[b] = rep_array(0.0, packed_size);
    block_data[b, 1:prior_end] = to_array_1d(append_row(header, log_prior));
    if (P > 0 && block_sizes[b, 3] == 1) {
      matrix[count, n_terms] weights;
      for (row in 1:count) {
        int k = first + row - 1;
        int term = P + 1;
        weights[row, 1:P] = to_row_vector(indicators[k]);
        for (i in 1:P) {
          for (j in i:P) {
            // Fora da diagonal, o produto aparece duas vezes na forma quadrática.
            weights[row, term] =
              xtx[i, j] * indicators[k, i] * indicators[k, j] * (i == j ? 1 : 2);
            term += 1;
          }
        }
      }
      block_data[b, (prior_end + 1):(prior_end + count * n_terms)] = to_array_1d(weights);
    }
  }
}

parameters {
  real alpha;
  vector[P] beta;
  real<lower=0> sigma_Y;
}

model {
  vector[P + 2] shared = append_row([alpha, sigma_Y]', beta);

  alpha ~ normal(0, 10);
  beta ~ normal(0, 5);
  sigma_Y ~ cauchy(0, 2.5);

  // model_block devolve um log_sum_exp por bloco. Aqui, combina os blocos.
  target += log_sum_exp(map_rect(model_block, shared, jobs, block_data, block_sizes));
}

generated quantities {
  vector[P] prior_inclusion = q;

  // Probabilidades condicionais de exclusão (coluna 1) e inclusão (coluna 2).
  matrix[P, 2] gamma_prob = rep_matrix(0, P, 2);
  int model_index;  // Linha de indicators sorteada nesta iteração.

  {
    // Recupera os pesos individuais na ordem das linhas de indicators.
    vector[P + 2] shared = append_row([alpha, sigma_Y]', beta);
    vector[K] lp = rep_vector(negative_infinity(), K);
    vector[K] model_prob;
    int first = 1;
    for (b in 1:n_blocks) {
      int last = first + block_sizes[b, 2] - 1;
      if (block_sizes[b, 3] == 1) {
        lp[first:last] = block_log_weights(shared, block_data[b], block_sizes[b]);
      }
      first = last + 1;
    }
    model_prob = softmax(lp);
    model_index = categorical_rng(model_prob);

    // Soma as probabilidades dos subconjuntos conforme excluam ou incluam j.
    for (k in 1:K) {
      for (j in 1:P) {
        gamma_prob[j, indicators[k, j] + 1] += model_prob[k];
      }
    }
  }
}
