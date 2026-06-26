/**
 * @file demo_lifting.c
 * @brief Interactive Demonstration of Lifting Theorems
 *
 * This demo visualizes:
 * 1. Decision trees for small Boolean functions
 * 2. Communication matrices for gadgets
 * 3. Lifting lower bounds for composed functions
 * 4. The relationship between DT complexity and CC
 */

#include "decision_tree.h"
#include "lifting_core.h"
#include "gadgets.h"
#include "communication_matrix.h"
#include "query_complexity.h"
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <string.h>

/* Print a decision tree in ASCII art */
static void print_dt_node(const dt_node_t *node, int indent, const char *prefix) {
    if (!node) return;
    for (int i = 0; i < indent; i++) printf("  ");
    if (node->type == DT_NODE_LEAF) {
        printf("%s [output=%d]\n", prefix, node->output);
    } else {
        printf("%s query x_%zu?\n", prefix, node->query_bit);
        char buf[256];
        snprintf(buf, sizeof(buf), "%s ├─0→", prefix);
        print_dt_node(node->child0, indent + 1, buf);
        snprintf(buf, sizeof(buf), "%s └─1→", prefix);
        print_dt_node(node->child1, indent + 1, buf);
    }
}

static void demo_decision_tree(void) {
    printf("═══════════════════════════════════════\n");
    printf("  Demo 1: Decision Trees\n");
    printf("═══════════════════════════════════════\n\n");

    const char *funcs[] = {"AND", "OR", "PARITY"};
    for (size_t i = 0; i < 3; i++) {
        bool_func_t *f = bool_func_from_name(3, funcs[i]);
        printf("Function: %s on 3 variables\n", funcs[i]);
        printf("Truth table: ");
        for (size_t x = 0; x < 8; x++) {
            printf("%d", bool_func_eval_int(f, x));
        }
        printf("\n");

        decision_tree_t *dt = dt_greedy_build(f);
        printf("Decision tree (greedy, depth=%zu):\n", dt_compute_depth(dt));
        print_dt_node(dt->root, 1, "root:");

        size_t D = qc_deterministic(f);
        size_t s = qc_sensitivity(f);
        size_t bs_val = qc_block_sensitivity(f);
        printf("D^dt=%zu, s=%zu, bs=%zu, C=%zu\n\n",
               D, s, bs_val, qc_certificate(f));

        dt_destroy(dt);
        bool_func_destroy(f);
    }
}

static void demo_gadgets(void) {
    printf("═══════════════════════════════════════\n");
    printf("  Demo 2: Gadget Communication Matrices\n");
    printf("═══════════════════════════════════════\n\n");

    const char *gadgets[] = {"NAND", "NOR", "XOR", "INDEX", "IP", "EQ"};
    for (size_t i = 0; i < 6; i++) {
        size_t param = 2;
        if (strcmp(gadgets[i], "INDEX") == 0) param = 2;
        if (strcmp(gadgets[i], "EQ") == 0) param = 2;
        if (strcmp(gadgets[i], "IP") == 0) param = 2;

        gadget_t *g = gadget_from_name(gadgets[i], param);
        if (!g) continue;

        printf("Gadget: %s (domain %zu x %zu)\n",
               gadgets[i], g->alice_domain, g->bob_domain);
        printf("  D=%zu  R=%zu  Q=%zu  log_chi=%zu\n",
               gadget_deterministic_cc(g),
               gadget_randomized_cc(g, 0.333),
               gadget_quantum_cc(g),
               gadget_log_chromatic_number(g));
        gadget_print_matrix(g);
        printf("\n");
        gadget_destroy(g);
    }
}

static void demo_lifting(void) {
    printf("═══════════════════════════════════════\n");
    printf("  Demo 3: Lifting Lower Bounds\n");
    printf("═══════════════════════════════════════\n\n");

    const char *outer_funcs[] = {"AND", "OR", "PARITY"};
    const char *gadget_names[] = {"NAND", "XOR", "INDEX"};

    for (size_t fi = 0; fi < 3; fi++) {
        for (size_t gi = 0; gi < 3; gi++) {
            bool_func_t *f = bool_func_from_name(3, outer_funcs[fi]);
            if (!f) continue;

            size_t param = (strcmp(gadget_names[gi], "INDEX") == 0) ? 4 : 0;
            gadget_t *g = gadget_from_name(gadget_names[gi], param);
            if (!g) { bool_func_destroy(f); continue; }

            size_t lower, upper;
            double ratio = lifting_theorem_verify(f, g, &lower, &upper);

            printf("%s o %s: D^dt=%zu, lower=%zu, upper=%zu, ratio=%.2f\n",
                   outer_funcs[fi], gadget_names[gi],
                   qc_deterministic(f), lower, upper, ratio);

            /* Also compute individual bounds */
            composed_func_t *cf = composed_func_create(f, g);
            if (cf) {
                size_t fool_lb = lifting_lower_bound_fooling(cf);
                size_t rank_lb = lifting_lower_bound_log_rank(cf);
                size_t disc_lb = lifting_lower_bound_discrepancy(cf);
                printf("  Fooling:%zu  LogRank:%zu  Discrepancy:%zu\n",
                       fool_lb, rank_lb, disc_lb);
                composed_func_destroy(cf);
            }

            gadget_destroy(g);
            bool_func_destroy(f);
        }
        printf("\n");
    }
}

static void demo_query_complexity_relations(void) {
    printf("═══════════════════════════════════════\n");
    printf("  Demo 4: Query Complexity Relations\n");
    printf("═══════════════════════════════════════\n\n");

    printf("Inequality chain for various functions:\n");
    printf("%-12s | D^dt | s | bs | C | s^2 >= bs? | C*bs >= D?\n", "Function");
    printf("%-12s-+-%s-+-%s-+-%s-+-%s-+-%s-+-%s\n",
           "------------", "----", "--", "--", "-", "-----------", "-----------");

    const char *funcs[] = {"AND", "OR", "PARITY", "MAJORITY"};
    for (size_t i = 0; i < 4; i++) {
        bool_func_t *f = bool_func_from_name(4, funcs[i]);
        if (!f) continue;
        size_t D = qc_deterministic(f);
        size_t s = qc_sensitivity(f);
        size_t bs_val = qc_block_sensitivity(f);
        size_t C = qc_certificate(f);

        printf("%-12s | %4zu | %2zu | %2zu | %2zu | %-11s | %-11s\n",
               funcs[i], D, s, bs_val, C,
               (bs_val <= s * s) ? "YES" : "NO",
               (D <= C * bs_val) ? "YES" : "NO");

        bool_func_destroy(f);
    }
    printf("\n  s <= bs <= C <= D   (standard chain for total functions)\n");
    printf("  D <= C * bs         (Nisan 1989)\n");
    printf("  bs <= s^2           (Sensitivity Theorem, Huang 2019)\n");
}

int main(void) {
    printf("\n");
    printf("  ╔══════════════════════════════════════════════╗\n");
    printf("  ║  mini-lifting-theorems — Interactive Demo    ║\n");
    printf("  ║  Lifting Theorems in Communication Complexity ║\n");
    printf("  ╚══════════════════════════════════════════════╝\n\n");

    demo_decision_tree();
    demo_gadgets();
    demo_lifting();
    demo_query_complexity_relations();

    printf("═══════════════════════════════════════\n");
    printf("  Demo Complete\n");
    printf("═══════════════════════════════════════\n");
    return 0;
}