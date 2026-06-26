/**
 * @file disc_rectangles.h
 * @brief Combinatorial Rectangle Theory for Communication Complexity
 *
 * Reference: Kushilevitz & Nisan (1997), Babai, Frankl, Simon (1986).
 *
 * A combinatorial rectangle R = A x B where A subset X, B subset Y
 * is the fundamental geometric object in communication complexity.
 * Every deterministic protocol induces a partition of the communication
 * matrix into monochromatic rectangles.
 *
 * Key concepts:
 *   - Rectangle: Cartesian product of row subset and column subset
 *   - Monochromatic: All entries in the rectangle have the same value
 *   - Cylinder intersection: More general than rectangles
 *   - Covering number: Min number of rectangles needed to cover all +1 entries
 *   - Partition number: Min number of disjoint monochromatic rectangles
 *   - Fooling set: Set of input pairs proving a lower bound on partition number
 *
 * This module provides rectangle enumeration, covering, and partition
 * algorithms that bridge deterministic protocols to discrepancy theory.
 */

#ifndef DISC_RECTANGLES_H
#define DISC_RECTANGLES_H

#include "discrepancy.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ================================================================== *
 *  L1: Rectangle Construction and Manipulation
 * ================================================================== */

/**
 * @brief Create a rectangle specified by row and column index arrays.
 *
 * @param rows   Array of row indices
 * @param nrows  Number of rows
 * @param cols   Array of column indices
 * @param ncols  Number of columns
 * @return Newly allocated rectangle (caller must destroy)
 */
disc_rectangle_t *disc_rect_from_lists(const size_t *rows, size_t nrows,
                                        const size_t *cols, size_t ncols);

/**
 * @brief Create a rectangle containing all cells (the "full" rectangle).
 */
disc_rectangle_t *disc_rect_full(size_t nrows, size_t ncols);

/**
 * @brief Create a copy of a rectangle.
 */
disc_rectangle_t *disc_rect_copy(const disc_rectangle_t *rect);

/**
 * @brief Check if a rectangle is monochromatic in the given matrix.
 *
 * @param mat   The sign matrix
 * @param rect  The rectangle to check
 * @param val   Output: the value (+1 or -1) if monochromatic
 * @return true if all entries in rect have the same sign
 */
bool disc_rect_is_monochromatic(const disc_matrix_t *mat,
                                 const disc_rectangle_t *rect, int8_t *val);

/* ================================================================== *
 *  L5: Rectangle Enumeration Algorithms
 * ================================================================== */

/**
 * @brief Enumerate all maximal contiguous monochromatic rectangles.
 *
 * A contiguous rectangle uses consecutive row and column indices.
 * This is a simpler enumeration than combinatorial rectangles but
 * is useful for initial discrepancy estimation.
 *
 * @param mat       The sign matrix
 * @param max_rects Maximum number of rectangles to return
 * @param n_found   Output: actual number found
 * @return Array of rectangles (caller must destroy each)
 */
disc_rectangle_t **disc_rects_contiguous_monochrome(const disc_matrix_t *mat,
                                                      size_t max_rects,
                                                      size_t *n_found);

/**
 * @brief Find the rectangle with maximum discrepancy (weighted deviation).
 *
 * Searches over all contiguous rectangles (r1..r2, c1..c2) to find
 * the one maximizing the absolute weighted sum.
 *
 * @param mat   The sign matrix
 * @param dist  The distribution
 * @return Rectangle achieving maximum discrepancy (caller must destroy)
 */
disc_rectangle_t *disc_rect_max_discrepancy(const disc_matrix_t *mat,
                                              const disc_distribution_t *dist);

/**
 * @brief Find the largest monochromatic rectangle containing a seed cell.
 *
 * Starts from (row, col) and greedily expands rows and columns while
 * maintaining monochromaticity.
 *
 * @param mat   The sign matrix
 * @param row   Seed row
 * @param col   Seed column
 * @return Maximal monochromatic rectangle containing the seed
 */
disc_rectangle_t *disc_rect_expand_monochrome(const disc_matrix_t *mat,
                                                size_t row, size_t col);

/* ================================================================== *
 *  L5: Rectangle Covering Algorithms
 * ================================================================== */

/**
 * @brief Greedy set cover: cover all +1 cells with few monochromatic rectangles.
 *
 * At each step, finds the largest monochromatic +1 rectangle that covers
 * uncovered +1 cells, adds it to the cover, and marks those cells as covered.
 *
 * This gives an upper bound on the covering number C^P(f).
 *
 * @param mat        The sign matrix
 * @param max_rects  Max rectangles to generate
 * @param rects      Output array (caller allocates, size max_rects)
 * @return Number of rectangles in the cover
 */
size_t disc_rect_greedy_cover_plus(const disc_matrix_t *mat, size_t max_rects,
                                     disc_rectangle_t **rects);

/**
 * @brief Compute the 0/1 covering number: min monochromatic rectangles
 *        covering all +1 entries.
 *
 * For deterministic protocols, D(f) >= log_2(C^0(f)) and
 * D(f) >= log_2(C^1(f)) where C^v is the covering number for value v.
 *
 * @param mat  The sign matrix
 * @return Lower bound estimate of covering number
 */
size_t disc_rect_covering_number_lb(const disc_matrix_t *mat);

/* ================================================================== *
 *  L6: Partition Number Analysis
 * ================================================================== */

/**
 * @brief Estimate the 1-partition number via recursive bisection.
 *
 * A partition of the communication matrix into monochromatic rectangles
 * corresponds to a deterministic protocol. The minimum number of
 * rectangles in such a partition is the partition number.
 *
 * We recursively split the matrix along rows or columns until each
 * piece is monochromatic.
 *
 * @param mat     The sign matrix
 * @param depth   Current recursion depth
 * @return Number of rectangles in the obtained partition
 */
size_t disc_rect_partition_recursive(const disc_matrix_t *mat, size_t depth);

/**
 * @brief Compute a lower bound on the partition number via fooling sets.
 *
 * A fooling set S of size k proves partition(f) >= k.
 * We construct S greedily by checking the fooling condition.
 *
 * @param mat  The sign matrix
 * @return Size of the found fooling set (lower bound on partition number)
 */
size_t disc_rect_fooling_set_lower_bound(const disc_matrix_t *mat);

/* ================================================================== *
 *  L6: Cylinder Intersections (Generalized Rectangles)
 * ================================================================== */

/**
 * @brief Check if a set of rows and columns forms a cylinder intersection.
 *
 * In the multiparty setting, rectangles are generalized to cylinder
 * intersections. In the 2-party case, cylinder intersections = rectangles.
 * This function verifies the Cartesian product property.
 *
 * @param rows   Row indices
 * @param nrows  Number of rows
 * @param cols   Column indices
 * @param ncols  Number of cols
 * @return true if the rows x cols form a valid rectangle (cylinder intersection)
 */
bool disc_is_cylinder_intersection(const size_t *rows, size_t nrows,
                                    const size_t *cols, size_t ncols);

/**
 * @brief Compute the discrepancy of a cylinder intersection in the
 *        Number-On-Forehead (NOF) multiparty model.
 *
 * In the NOF model with k parties, the input is (x_1,...,x_k) and
 * party i sees all x_j for j != i. The "rectangle" is a cylinder
 * intersection: the set of inputs consistent with k transcript messages.
 *
 * For k=2, this reduces to the standard rectangle discrepancy.
 *
 * @param mat        The k-dimensional sign tensor (flattened)
 * @param dims       Array of dimension sizes (length k)
 * @param k          Number of parties
 * @param cylinders  Array of k cylinder sets
 * @return Discrepancy of the cylinder intersection
 */
double disc_cylinder_discrepancy(const int8_t *mat, const size_t *dims,
                                  size_t k, const disc_rectangle_t **cylinders);

/* ================================================================== *
 *  L3: Rectangle Statistics
 * ================================================================== */

/**
 * @brief Compute the size distribution of monochromatic rectangles.
 *
 * Returns an array where bin[k] counts rectangles of size roughly 2^k.
 *
 * @param mat       The sign matrix
 * @param max_rects Maximum rectangles to sample
 * @param bins      Output histogram (caller allocates, size log2(N)+1)
 */
void disc_rect_size_histogram(const disc_matrix_t *mat, size_t max_rects,
                               size_t *bins);

/**
 * @brief Compute the average and maximum rectangle size in a partition.
 *
 * @param rects  Array of rectangles
 * @param n      Number of rectangles
 * @param avg    Output: average size
 * @param max_sz Output: maximum size
 */
void disc_rect_partition_stats(disc_rectangle_t **rects, size_t n,
                                double *avg, size_t *max_sz);

#ifdef __cplusplus
}
#endif

#endif /* DISC_RECTANGLES_H */
