/*
 * mcc_nih_lower_bounds.h — Multiparty NIH Model: Lower Bound Techniques
 *
 * L4 Fundamental Laws / L5 Algorithms
 *
 * Lower bounds in the k-party NIH model are significantly harder than
 * the 2-party case. Key techniques:
 *
 * 1. FOOLING SET METHOD (2-party generalization):
 *    A size-s fooling set for f implies D(f) >= log_2(s).
 *    Extended to k-party by considering input pairs.
 *
 * 2. RANK BOUND (2-party):
 *    D(f) >= log rank(M_f), where M_f is the communication matrix.
 *    For k-party NIH, rank lower bounds become more complex.
 *
 * 3. CYLINDER INTERSECTION (k-party):
 *    A k-party deterministic protocol partitions the input space
 *    into monochromatic cylinder intersections.
 *    Lower bound = log of minimum cylinder intersection cover.
 *
 * 4. INFORMATION COMPLEXITY:
 *    IC(f, mu) = minimum information that protocol must reveal.
 *    D(f) >= IC(f, mu) for any distribution mu.
 *
 * 5. DISCREPANCY METHOD (randomized):
 *    For distribution mu and discrepancy disc(f, mu),
 *    R_eps(f) >= log( (1-2eps) / disc(f, mu) ).
 *
 * Reference:
 *   Chattopadhyay, Pitassi (2016) — "The Story of Disjointness"
 *   Braverman et al. (2013) — "Information Complexity"
 *   Sherstov (2009) — "Multiparty Communication Complexity"
 *   Bar-Yossef et al. (2004) — "Discrepancy Method"
 */

#ifndef MCC_NIH_LOWER_BOUNDS_H
#define MCC_NIH_LOWER_BOUNDS_H

#include "mcc_nih_types.h"

/* ================================================================
 * Communication Matrix for 2-party Reduction
 * ================================================================ */

/*
 * For k-party functions, we can fix k-2 parties' inputs
 * and reduce to a 2-party problem. This yields lower bounds
 * via standard 2-party techniques.
 */

/* Communication matrix (2-party) — entry M[x][y] = f(x,y) */
typedef struct {
    size_t    rows;          /* input space size for Alice */
    size_t    cols;          /* input space size for Bob   */
    int     **data;          /* M[row][col] = f(row,col)   */
} MCCCommMatrix;

/* Allocate a communication matrix */
MCCCommMatrix *mcc_matrix_alloc(size_t rows, size_t cols);

/* Set an entry in the matrix */
void mcc_matrix_set(MCCCommMatrix *mat, size_t r, size_t c, int val);

/* Get an entry */
int mcc_matrix_get(const MCCCommMatrix *mat, size_t r, size_t c);

/* Free the matrix */
void mcc_matrix_free(MCCCommMatrix *mat);

/* ================================================================
 * Fooling Set Method
 * ================================================================ */

/*
 * A fooling set for function f is a set S of input pairs
 * such that:
 *   1. For all (x,y) in S, f(x,y) = v (same value)
 *   2. For all distinct (x1,y1), (x2,y2) in S,
 *      either f(x1,y2) != v or f(x2,y1) != v
 *
 * Theorem: D(f) >= log_2(|S|)
 */

/* A single fooling pair */
typedef struct {
    uint64_t *x;     /* Alice input */
    uint64_t *y;     /* Bob input */
    size_t    n;     /* input length in bits */
} MCCFoolingPair;

/* A fooling set */
typedef struct {
    MCCFoolingPair *pairs;
    size_t          size;
    size_t          capacity;
    int             value;  /* common f-value */
    size_t          n;      /* input length per party */
} MCCFoolingSet;

/* Initialize a fooling set */
void mcc_fooling_set_init(MCCFoolingSet *fs, size_t n, int value);

/* Add a pair to the fooling set (validates fooling condition) */
bool mcc_fooling_set_add(MCCFoolingSet *fs, const uint64_t *x, const uint64_t *y);

/* Get lower bound from fooling set size */
size_t mcc_fooling_set_bound(const MCCFoolingSet *fs);

/* Free fooling set */
void mcc_fooling_set_free(MCCFoolingSet *fs);

/* ================================================================
 * Rectangle Partition Method (2-party)
 * ================================================================ */

/*
 * A rectangle R = A × B in the communication matrix is
 * monochromatic if f(a,b) is constant on R.
 * Deterministic communication complexity = log(min #rectangles
 * needed to cover all 1-inputs).
 */

/* A monochromatic rectangle */
typedef struct {
    size_t   *row_indices;     /* rows in this rectangle */
    size_t   *col_indices;     /* cols in this rectangle */
    size_t    num_rows;
    size_t    num_cols;
    int       value;           /* constant value on this rectangle */
} MCCRectangle;

/* Compute minimum rectangle cover size of a matrix */
size_t mcc_rectangle_cover_number(const MCCCommMatrix *mat);

/* Check if a submatrix is a monochromatic rectangle */
bool mcc_is_monochrome_rectangle(const MCCCommMatrix *mat,
    const size_t *rows, size_t nrows,
    const size_t *cols, size_t ncols,
    int *value);

/* ================================================================
 * Cylinder Intersection Method (k-party)
 * ================================================================ */

/*
 * In k-party NIH model, a protocol partitions the input space
 * into cylinder intersections. A cylinder for player i fixes
 * that player's input to a specific set (independent of others).
 *
 * Cylinder_i = C_i where C_i restricts player i's input
 * Cylinder Intersection = ∩_{i=1}^k Cylinder_i
 *
 * D_k(f) >= log(chi(f)), where chi(f) = min number of
 * monochromatic cylinder intersections covering inputs.
 */

/* A cylinder for one player (fixes a set of their inputs) */
typedef struct {
    int       player_id;
    uint64_t *input_mask;    /* which bits are fixed */
    uint64_t *input_values;  /* fixed values */
    size_t    n;             /* input length */
} MCCCylinder;

/* A cylinder intersection (product of k cylinders) */
typedef struct {
    int          k;
    MCCCylinder *cylinders;  /* one per player */
    int          value;      /* constant f-value on this intersection */
} MCCCylinderIntersection;

/* Allocate a cylinder intersection */
MCCCylinderIntersection *mcc_cylinder_intersection_alloc(int k, size_t n);

/* Check if an input tuple belongs to this cylinder intersection */
bool mcc_cylinder_contains(const MCCCylinderIntersection *ci,
    const uint64_t **inputs);

/* Set the constant value for this intersection */
void mcc_cylinder_set_value(MCCCylinderIntersection *ci, int value);

/* Free cylinder intersection */
void mcc_cylinder_intersection_free(MCCCylinderIntersection *ci);

/* Compute cylinder intersection cover number for k-party function */
size_t mcc_cylinder_cover_number(
    int (*f)(const uint64_t **, int k, size_t n),
    int k, size_t n);

/* ================================================================
 * Discrepancy Method (Randomized Lower Bounds)
 * ================================================================ */

/*
 * For a distribution mu over inputs and a combinatorial rectangle R,
 * the discrepancy is:
 *   disc(R) = |mu( {x in R | f(x)=1} ) - mu( {x in R | f(x)=0} )|
 *
 * For k-party, we consider cylinder intersections instead of rectangles.
 *
 * disc(f, mu) = max_{cylinder intersection C} disc(C)
 *
 * R_eps(f) >= log( (1 - 2eps) / disc(f, mu) )
 */

/* Compute discrepancy of a matrix w.r.t. a distribution */
double mcc_discrepancy_2party(const MCCCommMatrix *mat,
    const double *row_prob, const double *col_prob);

/* Compute discrepancy for k-party NIH w.r.t. product distribution */
double mcc_discrepancy_kparty(
    int (*f)(const uint64_t **, int k, size_t n),
    int k, size_t n,
    const double **marginal_probs); /* marginal_probs[i][x] */

/* Get randomized lower bound from discrepancy */
double mcc_discrepancy_bound(double discrepancy, double eps);

/* ================================================================
 * Information Complexity Lower Bound
 * ================================================================ */

/*
 * Information complexity (IC) measures the amount of information
 * about the inputs that the transcript reveals.
 *
 * IC_mu(f, eps) = min_{protocols with error eps} I(X; Π | R)
 *
 * Theorem: R_eps(f) >= IC_mu(f, eps) for all mu
 */

/* Compute empirical mutual information between transcript and inputs */
double mcc_information_cost(const MCCTranscript *transcript,
    const uint64_t **inputs, int k, size_t n,
    const double *input_prob);

/* Compute information complexity via external information */
double mcc_external_information_cost(
    int (*f)(const uint64_t **, int k, size_t n),
    int k, size_t n,
    const double *input_dist);

/* ================================================================
 * Rank Method (Algebraic Lower Bound)
 * ================================================================ */

/*
 * For a 2-party function f, the communication matrix M_f[x,y] = f(x,y).
 * Theorem: D(f) >= log rank(M_f)   (if f is Boolean)
 *          N(f) >= log rank+(M_f)  (nonnegative rank)
 *
 * For k-party, the rank method generalizes via tensor rank.
 */

/* Compute rank of a matrix using Gaussian elimination (over reals) */
int mcc_matrix_rank(const MCCCommMatrix *mat);

/* Compute approximate rank (rank of sign-representation) */
int mcc_matrix_approx_rank(const MCCCommMatrix *mat, double epsilon);

/* Compute lower bound from rank */
size_t mcc_rank_bound(const MCCCommMatrix *mat);

#endif /* MCC_NIH_LOWER_BOUNDS_H */
