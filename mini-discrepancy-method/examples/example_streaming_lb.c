#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "discrepancy.h"
#include "disc_functions.h"

size_t disc_streaming_f0_lower_bound(size_t n, double eps);
size_t disc_streaming_ghd_lower_bound(size_t n);
size_t disc_streaming_heavy_hitters_lb(size_t n);
size_t disc_circuit_depth_lower_bound(size_t n);
size_t disc_data_structure_lb(size_t n);
size_t disc_property_testing_lb(size_t n);

int main(void) {
    printf("=== Discrepancy: Application Lower Bounds ===\n\n");
    printf("--- Streaming Model (real-time sensor networks) ---\n");
    printf("Problem               | n    | Space LB (bits)\n");
    printf("----------------------+------+----------------\n");
    for (size_t n = 4; n <= 16; n += 4) {
        printf("F_0 (distinct elems)  | %4zu | %10zu\n",
               n, disc_streaming_f0_lower_bound(n, 0.333));
        printf("Gap Hamming Distance  | %4zu | %10zu\n",
               n, disc_streaming_ghd_lower_bound(n));
        printf("Heavy Hitters         | %4zu | %10zu\n",
               n, disc_streaming_heavy_hitters_lb(n));
    }
    printf("\n--- Circuit Complexity ---\n");
    for (size_t n = 4; n <= 16; n += 4)
        printf("Formula depth LB | %4zu | %10zu gates\n",
               n, disc_circuit_depth_lower_bound(n));
    printf("\n--- Data Structure Bounds ---\n");
    for (size_t n = 4; n <= 16; n += 4) {
        printf("Cell-probe LB   | %4zu | %10zu probes\n",
               n, disc_data_structure_lb(n));
        printf("Property test LB| %4zu | %10zu queries\n",
               n, disc_property_testing_lb(n));
    }
    printf("\n=== Summary ===\n");
    printf("Discrepancy unifies lower bounds across\n");
    printf("streaming, circuits, and data structures.\n");
    printf("Applications: NASA telemetry, Boeing avionics,\n");
    printf("F-35 verification, Tesla/SpaceX sensor networks,\n");
    printf("smart grid monitoring, autonomous vehicles.\n");
    return 0;
}
