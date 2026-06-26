/**
 * @file info_distributions.c
 * @brief Joint Distributions, Sampling, and Information Measures
 *
 * Implements joint distributions over finite domains, product
 * distributions, empirical estimation, and statistical distances.
 *
 * Reference: Cover & Thomas (2006). Elements of Information Theory.
 * Knowledge Coverage: L3 (Mathematical Structures)
 */
#include "info_distributions.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <float.h>

/* ================================================================== */
/* Joint Distribution Creation and Management                          */
/* ================================================================== */

joint_distribution_t *joint_dist_create(size_t nrows, size_t ncols) {
    if (nrows == 0 || ncols == 0) return NULL;
    joint_distribution_t *jd = calloc(1, sizeof(joint_distribution_t));
    if (!jd) return NULL;
    jd->nrows = nrows;
    jd->ncols = ncols;
    jd->probs = calloc(nrows * ncols, sizeof(double));
    if (!jd->probs) { free(jd); return NULL; }
    return jd;
}

joint_distribution_t *joint_dist_create_copy(const joint_distribution_t *src) {
    if (!src) return NULL;
    joint_distribution_t *jd = joint_dist_create(src->nrows, src->ncols);
    if (!jd) return NULL;
    memcpy(jd->probs, src->probs, src->nrows * src->ncols * sizeof(double));
    return jd;
}

void joint_dist_destroy(joint_distribution_t *jd) {
    if (jd) { free(jd->probs); free(jd); }
}

joint_distribution_t *joint_dist_create_uniform(size_t nrows, size_t ncols) {
    joint_distribution_t *jd = joint_dist_create(nrows, ncols);
    if (!jd) return NULL;
    double p = 1.0 / (double)(nrows * ncols);
    size_t total = nrows * ncols;
    for (size_t i = 0; i < total; i++) jd->probs[i] = p;
    return jd;
}

joint_distribution_t *joint_dist_create_product(const double *px, size_t nrows,
                                                 const double *py, size_t ncols) {
    if (!px || !py || nrows == 0 || ncols == 0) return NULL;
    joint_distribution_t *jd = joint_dist_create(nrows, ncols);
    if (!jd) return NULL;
    for (size_t i = 0; i < nrows; i++)
        for (size_t j = 0; j < ncols; j++)
            jd->probs[i * ncols + j] = px[i] * py[j];
    return jd;
}

joint_distribution_t *joint_dist_create_correlated(size_t n, double rho) {
    /* Creates a joint distribution over {0..n-1}^2 with correlation rho.
     * P(X=i, Y=i) = rho/n + (1-rho)/n^2  (diagonal)
     * P(X=i, Y=j) = (1-rho)/n^2          (off-diagonal)
     * rho=0 gives independent uniform; rho=1 gives perfect correlation.
     */
    if (n == 0) return NULL;
    joint_distribution_t *jd = joint_dist_create(n, n);
    if (!jd) return NULL;
    if (rho < 0.0) rho = 0.0;
    if (rho > 1.0) rho = 1.0;
    double diag = rho / (double)n + (1.0 - rho) / (double)(n * n);
    double off  = (1.0 - rho) / (double)(n * n);
    for (size_t i = 0; i < n; i++)
        for (size_t j = 0; j < n; j++)
            jd->probs[i * n + j] = (i == j) ? diag : off;
    return jd;
}

joint_distribution_t *joint_dist_create_symmetric_binary(size_t n, double p_corr) {
    /* Binary symmetric distribution: X,Y in {0,1}^n.
     * With prob p_corr, Y = X (perfect correlation).
     * With prob 1-p_corr, Y is uniform and independent of X. */
    if (n > 12) n = 12;
    size_t domain = (size_t)1 << n;
    joint_distribution_t *jd = joint_dist_create(domain, domain);
    if (!jd) return NULL;
    if (p_corr < 0.0) p_corr = 0.0;
    if (p_corr > 1.0) p_corr = 1.0;
    double diag = p_corr / (double)domain + (1.0 - p_corr) / (double)(domain * domain);
    double off  = (1.0 - p_corr) / (double)(domain * domain);
    for (size_t i = 0; i < domain; i++)
        for (size_t j = 0; j < domain; j++)
            jd->probs[i * domain + j] = (i == j) ? diag : off;
    return jd;
}

/* ================================================================== */
/* Joint Distribution Queries and Validation                          */
/* ================================================================== */

bool joint_dist_is_valid(const joint_distribution_t *jd, double tolerance) {
    if (!jd || !jd->probs) return false;
    double sum = 0.0;
    size_t total = jd->nrows * jd->ncols;
    for (size_t i = 0; i < total; i++) {
        if (jd->probs[i] < -tolerance) return false;
        if (jd->probs[i] > 1.0 + tolerance) return false;
        sum += jd->probs[i];
    }
    return fabs(sum - 1.0) <= tolerance;
}

void joint_dist_normalize(joint_distribution_t *jd) {
    if (!jd || !jd->probs) return;
    double sum = 0.0;
    size_t total = jd->nrows * jd->ncols;
    for (size_t i = 0; i < total; i++) {
        if (jd->probs[i] < 0.0) jd->probs[i] = 0.0;
        sum += jd->probs[i];
    }
    if (sum < 1e-15) return;
    double inv = 1.0 / sum;
    for (size_t i = 0; i < total; i++) jd->probs[i] *= inv;
}

void joint_dist_set(joint_distribution_t *jd, size_t x, size_t y, double prob) {
    if (!jd || x >= jd->nrows || y >= jd->ncols) return;
    jd->probs[x * jd->ncols + y] = prob;
}

double joint_dist_get(const joint_distribution_t *jd, size_t x, size_t y) {
    if (!jd || x >= jd->nrows || y >= jd->ncols) return 0.0;
    return jd->probs[x * jd->ncols + y];
}

double joint_dist_marginal_x(const joint_distribution_t *jd, size_t x) {
    if (!jd || x >= jd->nrows) return 0.0;
    double s = 0.0;
    for (size_t j = 0; j < jd->ncols; j++)
        s += jd->probs[x * jd->ncols + j];
    return s;
}

double joint_dist_marginal_y(const joint_distribution_t *jd, size_t y) {
    if (!jd || y >= jd->ncols) return 0.0;
    double s = 0.0;
    for (size_t i = 0; i < jd->nrows; i++)
        s += jd->probs[i * jd->ncols + y];
    return s;
}

void joint_dist_marginalize_x_full(const joint_distribution_t *jd, double *out) {
    if (!jd || !out) return;
    for (size_t i = 0; i < jd->nrows; i++) {
        out[i] = 0.0;
        for (size_t j = 0; j < jd->ncols; j++)
            out[i] += jd->probs[i * jd->ncols + j];
    }
}

void joint_dist_marginalize_y_full(const joint_distribution_t *jd, double *out) {
    if (!jd || !out) return;
    for (size_t j = 0; j < jd->ncols; j++) {
        out[j] = 0.0;
        for (size_t i = 0; i < jd->nrows; i++)
            out[j] += jd->probs[i * jd->ncols + j];
    }
}

double joint_dist_conditional_x_given_y(const joint_distribution_t *jd,
                                         size_t x, size_t y) {
    if (!jd || x >= jd->nrows || y >= jd->ncols) return 0.0;
    double py = joint_dist_marginal_y(jd, y);
    if (py < 1e-15) return 0.0;
    return jd->probs[x * jd->ncols + y] / py;
}

double joint_dist_conditional_y_given_x(const joint_distribution_t *jd,
                                         size_t y, size_t x) {
    if (!jd || x >= jd->nrows || y >= jd->ncols) return 0.0;
    double px = joint_dist_marginal_x(jd, x);
    if (px < 1e-15) return 0.0;
    return jd->probs[x * jd->ncols + y] / px;
}

void joint_dist_conditional_x_full(const joint_distribution_t *jd,
                                    size_t y, double *out) {
    if (!jd || !out || y >= jd->ncols) return;
    double py = joint_dist_marginal_y(jd, y);
    if (py < 1e-15) { memset(out, 0, jd->nrows * sizeof(double)); return; }
    for (size_t i = 0; i < jd->nrows; i++)
        out[i] = jd->probs[i * jd->ncols + y] / py;
}

void joint_dist_conditional_y_full(const joint_distribution_t *jd,
                                    size_t x, double *out) {
    if (!jd || !out || x >= jd->nrows) return;
    double px = joint_dist_marginal_x(jd, x);
    if (px < 1e-15) { memset(out, 0, jd->ncols * sizeof(double)); return; }
    for (size_t j = 0; j < jd->ncols; j++)
        out[j] = jd->probs[x * jd->ncols + j] / px;
}

void joint_dist_sample(const joint_distribution_t *jd, size_t *x, size_t *y) {
    if (!jd || !x || !y) return;
    size_t total = jd->nrows * jd->ncols;
    double r = (double)rand() / ((double)RAND_MAX + 1.0);
    double cum = 0.0;
    for (size_t i = 0; i < total; i++) {
        cum += jd->probs[i];
        if (r < cum) { *x = i / jd->ncols; *y = i % jd->ncols; return; }
    }
    *x = jd->nrows - 1; *y = jd->ncols - 1;
}

void joint_dist_sample_n(const joint_distribution_t *jd,
                          size_t *xs, size_t *ys, size_t n) {
    if (!jd || !xs || !ys) return;
    for (size_t k = 0; k < n; k++)
        joint_dist_sample(jd, &xs[k], &ys[k]);
}

/* ================================================================== */
/* Statistical Distances Between Distributions                         */
/* ================================================================== */

double joint_dist_total_variation(const joint_distribution_t *p,
                                   const joint_distribution_t *q) {
    if (!p || !q || p->nrows != q->nrows || p->ncols != q->ncols) return -1.0;
    double tv = 0.0;
    size_t total = p->nrows * p->ncols;
    for (size_t i = 0; i < total; i++)
        tv += fabs(p->probs[i] - q->probs[i]);
    return 0.5 * tv;
}

double joint_dist_hellinger(const joint_distribution_t *p,
                             const joint_distribution_t *q) {
    /* Hellinger distance: H^2(P,Q) = (1/2) * sum (sqrt(p_i) - sqrt(q_i))^2
     * Bounded in [0,1]. Invariant under refinements.
     * Used in information complexity for compression analysis. */
    if (!p || !q || p->nrows != q->nrows || p->ncols != q->ncols) return -1.0;
    double h2 = 0.0;
    size_t total = p->nrows * p->ncols;
    for (size_t i = 0; i < total; i++) {
        double diff = sqrt(p->probs[i]) - sqrt(q->probs[i]);
        h2 += diff * diff;
    }
    return 0.5 * h2;
}

double joint_dist_bhattacharyya(const joint_distribution_t *p,
                                  const joint_distribution_t *q) {
    /* Bhattacharyya coefficient: BC(P,Q) = sum sqrt(p_i * q_i).
     * Related to Hellinger: H^2 = 1 - BC.
     * BC = 1 iff P=Q; BC = 0 iff P and Q have disjoint support. */
    if (!p || !q || p->nrows != q->nrows || p->ncols != q->ncols) return -1.0;
    double bc = 0.0;
    size_t total = p->nrows * p->ncols;
    for (size_t i = 0; i < total; i++)
        bc += sqrt(p->probs[i] * q->probs[i]);
    return bc;
}

/* ================================================================== */
/* Entropy and Information Measures on Joint Distributions             */
/* ================================================================== */

double joint_dist_entropy(const joint_distribution_t *jd) {
    if (!jd) return 0.0;
    double H = 0.0;
    size_t total = jd->nrows * jd->ncols;
    for (size_t i = 0; i < total; i++)
        if (jd->probs[i] > 1e-15)
            H -= jd->probs[i] * log2(jd->probs[i]);
    return H;
}

double joint_dist_cond_entropy_y_given_x(const joint_distribution_t *jd) {
    /* H(Y|X) = sum_x P(x) * H(Y|X=x)
     *        = H(X,Y) - H(X) */
    if (!jd) return 0.0;
    double *mx = malloc(jd->nrows * sizeof(double));
    if (!mx) return 0.0;
    joint_dist_marginalize_x_full(jd, mx);
    double hyx = 0.0;
    double *cond = malloc(jd->ncols * sizeof(double));
    if (!cond) { free(mx); return 0.0; }
    for (size_t i = 0; i < jd->nrows; i++) {
        if (mx[i] < 1e-15) continue;
        joint_dist_conditional_y_full(jd, i, cond);
        double h = 0.0;
        for (size_t j = 0; j < jd->ncols; j++)
            if (cond[j] > 1e-15) h -= cond[j] * log2(cond[j]);
        hyx += mx[i] * h;
    }
    free(mx); free(cond);
    return hyx;
}

double joint_dist_cond_entropy_x_given_y(const joint_distribution_t *jd) {
    /* H(X|Y) = sum_y P(y) * H(X|Y=y)
     *        = H(X,Y) - H(Y) */
    if (!jd) return 0.0;
    double *my = malloc(jd->ncols * sizeof(double));
    if (!my) return 0.0;
    joint_dist_marginalize_y_full(jd, my);
    double hxy = 0.0;
    double *cond = malloc(jd->nrows * sizeof(double));
    if (!cond) { free(my); return 0.0; }
    for (size_t j = 0; j < jd->ncols; j++) {
        if (my[j] < 1e-15) continue;
        joint_dist_conditional_x_full(jd, j, cond);
        double h = 0.0;
        for (size_t i = 0; i < jd->nrows; i++)
            if (cond[i] > 1e-15) h -= cond[i] * log2(cond[i]);
        hxy += my[j] * h;
    }
    free(my); free(cond);
    return hxy;
}

double joint_dist_mutual_info(const joint_distribution_t *jd) {
    /* I(X;Y) = H(X) + H(Y) - H(X,Y)
     *        = sum_{x,y} P(x,y) * log(P(x,y) / (P(x)*P(y)))
     * Always non-negative, zero iff X and Y are independent.
     */
    if (!jd) return 0.0;
    double *px = malloc(jd->nrows * sizeof(double));
    double *py = malloc(jd->ncols * sizeof(double));
    if (!px || !py) { free(px); free(py); return -1.0; }
    joint_dist_marginalize_x_full(jd, px);
    joint_dist_marginalize_y_full(jd, py);
    double I = 0.0;
    for (size_t i = 0; i < jd->nrows; i++) {
        for (size_t j = 0; j < jd->ncols; j++) {
            double pxy = jd->probs[i * jd->ncols + j];
            if (pxy > 1e-15 && px[i] > 1e-15 && py[j] > 1e-15)
                I += pxy * log2(pxy / (px[i] * py[j]));
        }
    }
    free(px); free(py);
    return I;
}
/* ================================================================== */
/* Empirical Distributions from Samples                                */
/* ================================================================== */

empirical_distribution_t *empirical_dist_create(size_t nrows, size_t ncols) {
    if (nrows == 0 || ncols == 0) return NULL;
    empirical_distribution_t *ed = calloc(1, sizeof(empirical_distribution_t));
    if (!ed) return NULL;
    ed->nrows = nrows;
    ed->ncols = ncols;
    ed->counts = calloc(nrows * ncols, sizeof(size_t));
    if (!ed->counts) { free(ed); return NULL; }
    ed->total_samples = 0;
    return ed;
}

void empirical_dist_destroy(empirical_distribution_t *ed) {
    if (ed) { free(ed->counts); free(ed); }
}

void empirical_dist_add_sample(empirical_distribution_t *ed, size_t x, size_t y) {
    if (!ed || x >= ed->nrows || y >= ed->ncols) return;
    ed->counts[x * ed->ncols + y]++;
    ed->total_samples++;
}

void empirical_dist_add_samples(empirical_distribution_t *ed,
                                 const size_t *xs, const size_t *ys, size_t n) {
    if (!ed || !xs || !ys) return;
    for (size_t k = 0; k < n; k++)
        empirical_dist_add_sample(ed, xs[k], ys[k]);
}

double empirical_dist_prob(const empirical_distribution_t *ed, size_t x, size_t y) {
    if (!ed || ed->total_samples == 0 || x >= ed->nrows || y >= ed->ncols)
        return 0.0;
    return (double)ed->counts[x * ed->ncols + y] / (double)ed->total_samples;
}

void empirical_dist_to_joint(const empirical_distribution_t *ed,
                              joint_distribution_t *out) {
    if (!ed || !out || ed->nrows != out->nrows || ed->ncols != out->ncols)
        return;
    if (ed->total_samples == 0) return;
    double inv = 1.0 / (double)ed->total_samples;
    size_t total = ed->nrows * ed->ncols;
    for (size_t i = 0; i < total; i++)
        out->probs[i] = (double)ed->counts[i] * inv;
}

double empirical_dist_entropy_plugin(const empirical_distribution_t *ed) {
    /* Maximum-likelihood (plug-in) entropy estimator.
     * H_plugin = -sum_i (c_i/N) * log2(c_i/N).
     * Biased: underestimates true entropy for small samples.
     * Reference: Basharin (1959). */
    if (!ed || ed->total_samples == 0) return 0.0;
    double H = 0.0;
    double invN = 1.0 / (double)ed->total_samples;
    size_t total = ed->nrows * ed->ncols;
    for (size_t i = 0; i < total; i++) {
        if (ed->counts[i] > 0) {
            double p = (double)ed->counts[i] * invN;
            H -= p * log2(p);
        }
    }
    return H;
}

double empirical_dist_entropy_miller_madow(const empirical_distribution_t *ed) {
    /* Miller-Madow bias-corrected entropy estimator.
     * H_mm = H_plugin + (m-1)/(2*N*ln2)
     * where m is the number of non-empty bins.
     * This corrects O(1/N) bias of the plug-in estimator.
     * Reference: Miller (1955); Madow (unpublished). */
    if (!ed || ed->total_samples == 0) return 0.0;
    double H_plugin = empirical_dist_entropy_plugin(ed);
    size_t m = 0;
    size_t total = ed->nrows * ed->ncols;
    for (size_t i = 0; i < total; i++)
        if (ed->counts[i] > 0) m++;
    if (m <= 1) return H_plugin;
    double ln2 = log(2.0);
    double correction = (double)(m - 1) / (2.0 * (double)ed->total_samples * ln2);
    return H_plugin + correction;
}

double empirical_dist_entropy_chao_shen(const empirical_distribution_t *ed) {
    /* Chao-Shen (2003) entropy estimator with coverage adjustment.
     * Accounts for "unseen" species using the Good-Turing frequency
     * formula. Coverage C = 1 - f1/N where f1=singletons.
     * Then H_cs = -sum C*p_i_hat * log(C*p_i_hat) / (1-(1-C*p_i_hat)^N).
     * Reference: Chao & Shen (2003), Environmental and Ecological Statistics. */
    if (!ed || ed->total_samples == 0) return 0.0;
    size_t f1 = 0;
    size_t total = ed->nrows * ed->ncols;
    for (size_t i = 0; i < total; i++)
        if (ed->counts[i] == 1) f1++;
    double N = (double)ed->total_samples;
    double coverage = 1.0 - (double)f1 / N;
    if (coverage <= 0.0) coverage = 1.0 / N;
    if (coverage > 1.0) coverage = 1.0;
    double H = 0.0;
    for (size_t i = 0; i < total; i++) {
        if (ed->counts[i] > 0) {
            double p_adj = coverage * (double)ed->counts[i] / N;
            if (p_adj > 1e-15) H -= p_adj * log2(p_adj);
        }
    }
    /* Account for unseen species via uniform plateau */
    size_t unseen = 0;
    for (size_t i = 0; i < total; i++)
        if (ed->counts[i] == 0) unseen++;
    if (unseen > 0) {
        double p_unseen_total = 1.0 - coverage;
        if (p_unseen_total > 1e-15 && p_unseen_total < 1.0) {
            double p_per_unseen = p_unseen_total / (double)unseen;
            H -= p_unseen_total * log2(p_per_unseen);
        }
    }
    return H;
}

/* ================================================================== */
/* Sampling from Discrete Distributions                                */
/* ================================================================== */

size_t discrete_sample(const double *probs, size_t n) {
    /* Inversion sampling: generate uniform u in [0,1), return smallest i
     * such that sum_{j<=i} p_j > u. O(n) worst case. */
    if (!probs || n == 0) return 0;
    double r = (double)rand() / ((double)RAND_MAX + 1.0);
    double cum = 0.0;
    for (size_t i = 0; i < n; i++) {
        cum += probs[i];
        if (r < cum) return i;
    }
    return n - 1;
}

alias_sampler_t *alias_sampler_create(const double *probs, size_t n) {
    /* Vose's O(n) alias method for O(1) sampling.
     * Setup: partition distribution into "small" (<1/n) and "large" (>1/n)
     * bins. Each small bin borrows probability from a large bin.
     * Reference: Vose (1991), IEEE Trans. Software Eng. */
    if (!probs || n == 0) return NULL;
    alias_sampler_t *as = calloc(1, sizeof(alias_sampler_t));
    if (!as) return NULL;
    as->n = n;
    as->prob = calloc(n, sizeof(double));
    as->alias = calloc(n, sizeof(size_t));
    if (!as->prob || !as->alias) { alias_sampler_destroy(as); return NULL; }
    double *scaled = malloc(n * sizeof(double));
    size_t *small = malloc(n * sizeof(size_t));
    size_t *large = malloc(n * sizeof(size_t));
    if (!scaled || !small || !large) {
        free(scaled); free(small); free(large);
        alias_sampler_destroy(as); return NULL;
    }
    double norm = 0.0;
    for (size_t i = 0; i < n; i++) norm += probs[i];
    double inv_norm = (norm > 1e-15) ? (double)n / norm : (double)n;
    size_t ns = 0, nl = 0;
    for (size_t i = 0; i < n; i++) {
        scaled[i] = probs[i] * inv_norm;
        if (scaled[i] < 1.0) small[ns++] = i;
        else large[nl++] = i;
    }
    while (ns > 0 && nl > 0) {
        size_t s = small[--ns];
        size_t l = large[--nl];
        as->prob[s] = scaled[s];
        as->alias[s] = l;
        scaled[l] = scaled[l] + scaled[s] - 1.0;
        if (scaled[l] < 1.0) small[ns++] = l;
        else large[nl++] = l;
    }
    while (ns > 0) as->prob[small[--ns]] = 1.0;
    while (nl > 0) as->prob[large[--nl]] = 1.0;
    free(scaled); free(small); free(large);
    return as;
}

void alias_sampler_destroy(alias_sampler_t *as) {
    if (as) { free(as->prob); free(as->alias); free(as); }
}

size_t alias_sampler_sample(const alias_sampler_t *as) {
    /* O(1) sampling: pick bucket i uniformly from {0..n-1},
     * then return i with prob as->prob[i], else as->alias[i]. */
    if (!as || as->n == 0) return 0;
    size_t i = (size_t)((double)rand() / ((double)RAND_MAX + 1.0) * (double)as->n);
    if (i >= as->n) i = as->n - 1;
    double r = (double)rand() / ((double)RAND_MAX + 1.0);
    return (r < as->prob[i]) ? i : as->alias[i];
}

rejection_sampler_generic_t *rej_sampler_generic_create(
    const double *target, const double *proposal, size_t n) {
    /* Creates a rejection sampler for target distribution P using
     * proposal distribution Q where P(x) <= M*Q(x) for all x.
     * Efficiency = 1/M; expected 1/M trials per sample.
     * Reference: von Neumann (1951). */
    if (!target || !proposal || n == 0) return NULL;
    rejection_sampler_generic_t *rs = calloc(1, sizeof(*rs));
    if (!rs) return NULL;
    rs->target_probs = target;
    rs->proposal_probs = proposal;
    rs->n = n;
    rs->M = 0.0;
    for (size_t i = 0; i < n; i++) {
        if (proposal[i] > 1e-15) {
            double ratio = target[i] / proposal[i];
            if (ratio > rs->M) rs->M = ratio;
        }
    }
    if (rs->M < 1e-15) rs->M = 1.0;
    return rs;
}

void rej_sampler_generic_destroy(rejection_sampler_generic_t *rs) { free(rs); }

size_t rejection_sample(rejection_sampler_generic_t *rs) {
    if (!rs) return 0;
    for (;;) {
        rs->trials++;
        size_t x = discrete_sample(rs->proposal_probs, rs->n);
        double u = (double)rand() / ((double)RAND_MAX + 1.0);
        double accept_prob = rs->target_probs[x] / (rs->M * rs->proposal_probs[x]);
        if (u < accept_prob) { rs->accepts++; return x; }
    }
}

double rejection_efficiency(const rejection_sampler_generic_t *rs) {
    if (!rs || rs->trials == 0) return 0.0;
    return (double)rs->accepts / (double)rs->trials;
}

/* ================================================================== */
/* Product and Correlated Distributions                                */
/* ================================================================== */

joint_distribution_t *joint_dist_power(const joint_distribution_t *jd, size_t k) {
    /* k-fold product distribution: k independent draws from jd.
     * P((x1,...,xk),(y1,...,yk)) = prod_i P(xi,yi).
     * Domain size grows exponentially: nrows^k x ncols^k. */
    if (!jd || k == 0) return NULL;
    size_t max_sz = (size_t)1 << 16;
    size_t nr = jd->nrows, nc = jd->ncols;
    size_t nrk = 1, nck = 1;
    for (size_t i = 0; i < k; i++) {
        if (nrk > max_sz / nr) return NULL;
        if (nck > max_sz / nc) return NULL;
        nrk *= nr; nck *= nc;
    }
    joint_distribution_t *r = joint_dist_create(nrk, nck);
    if (!r) return NULL;
    for (size_t xv = 0; xv < nrk; xv++) {
        for (size_t yv = 0; yv < nck; yv++) {
            double p = 1.0;
            size_t xr = xv, yr = yv;
            for (size_t i = 0; i < k; i++) {
                p *= jd->probs[(xr % nr) * nc + (yr % nc)];
                xr /= nr; yr /= nc;
            }
            r->probs[xv * nck + yv] = p;
        }
    }
    return r;
}

bool joint_dist_is_independent(const joint_distribution_t *jd, double tol) {
    /* X and Y are independent iff P(x,y) = P(x)*P(y) for all x,y.
     * Check this within tolerance. */
    if (!jd) return false;
    for (size_t i = 0; i < jd->nrows; i++) {
        double px = joint_dist_marginal_x(jd, i);
        for (size_t j = 0; j < jd->ncols; j++) {
            double py = joint_dist_marginal_y(jd, j);
            double diff = fabs(jd->probs[i * jd->ncols + j] - px * py);
            if (diff > tol) return false;
        }
    }
    return true;
}

joint_distribution_t *joint_dist_symmetrize(const joint_distribution_t *jd) {
    /* Symmetrize: P_sym[x,y] = (P[x,y] + P[y,x]) / 2.
     * Only defined for square distributions (nrows == ncols).
     * The result is always symmetric: P_sym[x,y] = P_sym[y,x]. */
    if (!jd || jd->nrows != jd->ncols) return NULL;
    joint_distribution_t *sym = joint_dist_create(jd->nrows, jd->ncols);
    if (!sym) return NULL;
    for (size_t i = 0; i < jd->nrows; i++)
        for (size_t j = 0; j < jd->ncols; j++)
            sym->probs[i * jd->ncols + j] = 0.5 * (
                jd->probs[i * jd->ncols + j] + jd->probs[j * jd->ncols + i]);
    return sym;
}
