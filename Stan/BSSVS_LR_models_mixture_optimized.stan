data {
  int<lower=0> N;
  int<lower=0> P;
  matrix[N, P] X;
  vector[N] Y;
  int<lower=0> K;
  array[K, P] int indicators;
  real<lower=0> a_p;
  real<lower=0> b_p;
}
transformed data {
  real y_sum;
  real y_sq_sum;
  vector[P] xty;
  vector[P] xt1;
  matrix[P, P] xtx;
  array[K] vector[P] indicator_vectors;
  
  y_sum = sum(Y);
  y_sq_sum = dot_self(Y);
  xty = X' * Y;
  xt1 = X' * rep_vector(1.0, N);
  xtx = X' * X;
  
  for (k in 1 : K) {
    indicator_vectors[k] = to_vector(indicators[k,  : ]);
  }
}
parameters {
  array[P] real<lower=0, upper=1> p;
  real alpha;
  vector[P] beta;
  real<lower=0> sigma_Y;
}
transformed parameters {
  vector[K] lp;
  
  for (k in 1 : K) {
    vector[P] beta_k;
    real sse;
    
    // β_k ​= β ⊙ γ_k​.
    beta_k = beta .* indicator_vectors[k];
    
    // μ_k ​= α1 + X β_k​
    // SSE = (Y - μ_k)'(Y - μ_k)
    //     = (Y - α1 - X β)'(Y - α - X β)
    //     = Y'Y - 2α Y'1 − 2β_k'​X'Y + Nα² + 2α β_k' ​X'1 + β_k'​ X'X β_k​
    sse = y_sq_sum - 2.0 * alpha * y_sum - 2.0 * dot_product(beta_k, xty)
          + N * square(alpha) + 2.0 * alpha * dot_product(beta_k, xt1)
          + dot_product(beta_k, xtx * beta_k);
    
    // log p(Y | μ_k, σ) = -N/2 log(2π) - N log(σ) - SSE/(2σ²)
    lp[k] = -0.5 * N * log(2.0 * pi()) - N * log(sigma_Y)
            - 0.5 * sse / square(sigma_Y);
    
    // log p(Y | μ_k, σ) + log p(γ_k | p)
    lp[k] += bernoulli_lpmf(indicators[k,  : ] | p);
  }
}
model {
  target += log_sum_exp(lp);
  alpha ~ normal(0, 10);
  beta ~ normal(0, 5);
  sigma_Y ~ cauchy(0, 2.5);
  p ~ beta(a_p, b_p);
}
generated quantities {
  int model_index;
  model_index = categorical_logit_rng(lp);
}
