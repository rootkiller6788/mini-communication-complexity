/**
 * @file info_distributions.h
 * @brief Joint Distributions, Sampling, and Information Measures
 *
 * Reference: Cover & Thomas (2006). Elements of Information Theory.
 *
 * This module implements probabilistic primitives for information
 * complexity: joint distributions over X x Y, product distributions,
 * correlated distributions, and statistical distance measures.
 *
 * Knowledge Coverage: L3 (Mathematical Structures)
 */

#ifndef INFO_DISTRIBUTIONS_H
#define INFO_DISTRIBUTIONS_H

#include <stdint.h>
#include <stddef.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================== */
/* L3: Joint Distributions over Finite Domains                         */
/* ================================================================== */

typedef struct {
    size_t nrows;
    size_t ncols;
    double *probs;
} joint_distribution_t;

joint_distribution_t *joint_dist_create(size_t nrows, size_t ncols);
joint_distribution_t *joint_dist_create_copy(const joint_distribution_t *src);
void joint_dist_destroy(joint_distribution_t *jd);
joint_distribution_t *joint_dist_create_uniform(size_t nrows, size_t ncols);
joint_distribution_t *joint_dist_create_product(const double *px, size_t nrows,
                                                 const double *py, size_t ncols);
joint_distribution_t *joint_dist_create_correlated(size_t n, double rho);
joint_distribution_t *joint_dist_create_symmetric_binary(size_t n, double p_corr);

bool joint_dist_is_valid(const joint_distribution_t *jd, double tolerance);
void joint_dist_normalize(joint_distribution_t *jd);
void joint_dist_set(joint_distribution_t *jd, size_t x, size_t y, double prob);
double joint_dist_get(const joint_distribution_t *jd, size_t x, size_t y);
double joint_dist_marginal_x(const joint_distribution_t *jd, size_t x);
double joint_dist_marginal_y(const joint_distribution_t *jd, size_t y);
void joint_dist_marginalize_x_full(const joint_distribution_t *jd, double *out);
void joint_dist_marginalize_y_full(const joint_distribution_t *jd, double *out);
double joint_dist_conditional_x_given_y(const joint_distribution_t *jd,
                                         size_t x, size_t y);
double joint_dist_conditional_y_given_x(const joint_distribution_t *jd,
                                         size_t y, size_t x);
void joint_dist_conditional_x_full(const joint_distribution_t *jd,
                                    size_t y, double *out);
void joint_dist_conditional_y_full(const joint_distribution_t *jd,
                                    size_t x, double *out);
void joint_dist_sample(const joint_distribution_t *jd, size_t *x, size_t *y);
void joint_dist_sample_n(const joint_distribution_t *jd,
                          size_t *xs, size_t *ys, size_t n);

double joint_dist_total_variation(const joint_distribution_t *p,
                                   const joint_distribution_t *q);
double joint_dist_hellinger(const joint_distribution_t *p,
                             const joint_distribution_t *q);
double joint_dist_bhattacharyya(const joint_distribution_t *p,
                                  const joint_distribution_t *q);
double joint_dist_entropy(const joint_distribution_t *jd);
double joint_dist_cond_entropy_y_given_x(const joint_distribution_t *jd);
double joint_dist_cond_entropy_x_given_y(const joint_distribution_t *jd);
double joint_dist_mutual_info(const joint_distribution_t *jd);

/* ================================================================== */
/* L3: Empirical Distributions from Samples                            */
/* ================================================================== */

typedef struct {
    size_t nrows;
    size_t ncols;
    size_t *counts;
    size_t total_samples;
} empirical_distribution_t;

empirical_distribution_t *empirical_dist_create(size_t nrows, size_t ncols);
void empirical_dist_destroy(empirical_distribution_t *ed);
void empirical_dist_add_sample(empirical_distribution_t *ed, size_t x, size_t y);
void empirical_dist_add_samples(empirical_distribution_t *ed,
                                 const size_t *xs, const size_t *ys, size_t n);
double empirical_dist_prob(const empirical_distribution_t *ed, size_t x, size_t y);
void empirical_dist_to_joint(const empirical_distribution_t *ed,
                              joint_distribution_t *out);
double empirical_dist_entropy_plugin(const empirical_distribution_t *ed);
double empirical_dist_entropy_miller_madow(const empirical_distribution_t *ed);
double empirical_dist_entropy_chao_shen(const empirical_distribution_t *ed);

/* ================================================================== */
/* L3: Sampling Methods                                                */
/* ================================================================== */

size_t discrete_sample(const double *probs, size_t n);

typedef struct {
    size_t n;
    double *prob;
    size_t *alias;
} alias_sampler_t;

alias_sampler_t *alias_sampler_create(const double *probs, size_t n);
void alias_sampler_destroy(alias_sampler_t *as);
size_t alias_sampler_sample(const alias_sampler_t *as);

typedef struct {
    const double *target_probs;
    const double *proposal_probs;
    double M;
    size_t n;
    size_t trials;
    size_t accepts;
} rejection_sampler_generic_t;

rejection_sampler_generic_t *rej_sampler_generic_create(
    const double *target, const double *proposal, size_t n);
void rej_sampler_generic_destroy(rejection_sampler_generic_t *rs);
size_t rejection_sample(rejection_sampler_generic_t *rs);
double rejection_efficiency(const rejection_sampler_generic_t *rs);

/* ================================================================== */
/* L3: Product and Correlated Distributions                            */
/* ================================================================== */

joint_distribution_t *joint_dist_power(const joint_distribution_t *jd, size_t k);
bool joint_dist_is_independent(const joint_distribution_t *jd, double tolerance);
joint_distribution_t *joint_dist_symmetrize(const joint_distribution_t *jd);

#ifdef __cplusplus
}
#endif

#endif /* INFO_DISTRIBUTIONS_H */
