functions {
  real coefficient_lpdf(vector b, array[] real p, array[] real t,
                        array[] real c) {
    int K = size(p);
    array[K] real ldens;
    for (i in 1 : K) {
      ldens[i] = log_mix(p[i], normal_lpdf(b[i] | 0, c[i] * t[i]),
                         normal_lpdf(b[i] | 0, t[i]));
    }
    return (sum(ldens));
  }
}
data {
  int<lower=0> N;
  int<lower=0> P;
  matrix[N, P] X;
  vector[N] Y;
  array[P] real<lower=0> tau;
  array[P] real<lower=0> c;
  real<lower=0> a_p;
  real<lower=0> b_p;
}
parameters {
  array[P] real<lower=0, upper=1> p;
  real alpha;
  vector[P] beta;
  real<lower=0> sigma_Y;
}
model {
  alpha ~ normal(0, 10);
  sigma_Y ~ cauchy(0, 2.5);
  p ~ beta(a_p, b_p);
  beta ~ coefficient(p, tau, c);
  Y ~ normal(X * beta + alpha, sigma_Y);
}
generated quantities {
  array[P] int<lower=0, upper=1> gamma;
  
  for (j in 1 : P) {
    real log_prob_spike = log1m(p[j]) + normal_lpdf(beta[j] | 0, tau[j]);
    real log_prob_slab = log(p[j]) + normal_lpdf(beta[j] | 0, c[j] * tau[j]);
    real prob_inc = exp(
                        log_prob_slab
                        - log_sum_exp(log_prob_slab, log_prob_spike));
    gamma[j] = bernoulli_rng(prob_inc);
  }
}
