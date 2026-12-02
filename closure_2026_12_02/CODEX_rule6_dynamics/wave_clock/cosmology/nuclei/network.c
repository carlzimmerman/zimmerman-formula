/* CLI adapter to the published AlterBBN v2.2 reaction network. */
#include "include.h"

int main(int argc, char **argv) {
    if (argc != 6) return 2;
    struct relicparam model = {0};
    struct errorparam errors = {0};
    double abundances[NNUC + 1] = {0};
    Init_cosmomodel(&model);
    model.eta0 = atof(argv[1]);
    model.failsafe = atoi(argv[2]);
    model.Tinit = atof(argv[3]) * 0.001 / K_to_eV; /* MeV to units of 10^9 K */
    model.b_cdm_ratio = INFINITY;
    model.life_neutron = 878.3;
    model.life_neutron_error = 0.4;
    if (strcmp(argv[4], "zero")) {
        FILE *file = fopen(argv[4], "r");
        if (!file) return 3;
        double table[2][NTABMAX] = {{0}};
        double t, rho;
        int n = 0;
        while (fscanf(file, "%lf %lf", &t, &rho) == 2) {
            if (n >= NTABMAX || !(rho > 0 && t > 0) || (n && t >= table[0][n-1])) return 4;
            table[0][n] = t; table[1][n] = rho;
            n++;
        }
        fclose(file);
        if (n < 2 || table[0][0] <= model.Tinit*K_to_eV) return 5;
        Init_dark_density_table(table, n, &model);
    }
    int status = nucl_single(&model, abundances, &errors);
    if (status || !(abundances[6] > 0 && abundances[6] < 1 && abundances[3] > 0)) return 6;
    printf("%.12g %.12g", abundances[6], abundances[3]);
    if (atoi(argv[5])) {
        double covariance[NNUC+1][NNUC+1];
        model.err = 3;
        if (!nucl_err(&model, abundances, covariance)) return 7;
        printf(" %.12g %.12g %.12g", covariance[6][6], covariance[3][3], covariance[6][3]);
    }
    putchar('\n');
    return 0;
}
