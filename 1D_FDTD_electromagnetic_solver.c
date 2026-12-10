#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define GRID_SIZE 200   // Number of spatial grid cells (N)
#define MAX_STEPS 450   // Total time steps to simulate
#define SOURCE_POS 50   // Spatial index where the pulse is injected (initial: 50)

int main(void){
    //Field arrays (initialized to 0.0)
    double Ex[GRID_SIZE] = {0.0};
    double Hy[GRID_SIZE] = {0.0};

    //Material property arrays (default: vacuum -> eps_r=1.0, mu_r=1.0)
    double eps_r[GRID_SIZE];
    double mu_r[GRID_SIZE];

    //Courant number (Sc <= 1.0 for 1D stability)
    const double Sc = 1.0;

    //Initialize material grid
    for (int k=0; k<GRID_SIZE; k++){
        eps_r[k] = 1.0;
        mu_r[k] = 1.0;

        //Place a dielectric slab (eps_r = 4.0) from cell 100 to 140
        if (k>=100 && k <=140){
            eps_r[k] = 4.0;
        }
    }

    //Precompute Mur 1st-order ABC coefficient for left and right boundaries
    double Sc_left = Sc / sqrt(eps_r[0]*mu_r[0]);
    double Sc_right = Sc / sqrt(eps_r[GRID_SIZE - 1]*mu_r[GRID_SIZE-1]);

    double abc_coeff_left = (Sc_left - 1.0) / (Sc_left + 1.0);
    double abc_coeff_right = (Sc_right - 1.0) / (Sc_right + 1.0);

    //Variables to store previous time-step boundary values for Mur ABC
    double ex_old_left = 0.0; // Stores E^n[1]
    double ex_old_right = 0.0; //Stores E^n[GRID_SIZE - 2]

    //Open a CSV file to save field snapshots for plotting
    FILE *fp = fopen("fdtd_1d_output.csv", "w");
    if (fp == NULL) {
        perror("Failed to open output file");
        return 1;
    }

    //Write CSV header
    fprintf(fp, "step,position,Ex,Hy,eps_r\n");

    // =====================================================
    // MAIN FDTD TIME-STEPPING LOOP (LEAPFROG INTERGRATION?)
    // =====================================================
    for (int n=0; n<MAX_STEPS; n++){

        // 1. Update Magnetic Field (Hy) at half-time step (n+1/2)
        // Loop runs to GRID_SIZE - 1 because Hy[k] needs Ex[k+1]
        for (int k=0; k<GRID_SIZE - 1; k++){
            Hy[k] = Hy[k] - (Sc/mu_r[k])*(Ex[k+1]-Ex[k]);
        }

        //Save interior values adjacent to boundaries BEFORE updating Ex
        ex_old_left = Ex[1];
        ex_old_right = Ex[GRID_SIZE-2];

        //2. Update Electric field (Ex) at integer time step (n+1)
        //Loop runs from 1 to GRID_SIZE - 2; boudaries (0 and N-1) handled by ABC
        for (int k=1; k<GRID_SIZE-1; k++){
            Ex[k] = Ex[k] - (Sc/eps_r[k])*(Hy[k]-Hy[k-1]);
        }

        //3. Inject Soft Source (Gaussian Pulse)
        //Adding (+=) instead of assigning (=) makes the source transparent to reflected waves
        double t0 = 40.0;
        double spread = 12.0;
        double pulse = exp(-0.5*pow(((double)n - t0) / spread, 2.0));
        Ex[SOURCE_POS] += pulse;

        //4. Apply 1st-Order Mur Absorbing Boundary Conditions
        Ex[0] = ex_old_left + abc_coeff_left * (Ex[1] - Ex[0]);
        Ex[GRID_SIZE - 1] = ex_old_right + abc_coeff_right * (Ex[GRID_SIZE - 2] - Ex[GRID_SIZE - 1]);

        // 5. Record snapshot every 10 time steps
        if (n % 10 == 0){
            for (int k=0; k<GRID_SIZE; k++){
                fprintf(fp, "%d,%d,%f,%f,%f\n", n, k, Ex[k], Hy[k], eps_r[k]);
            }
        }
    }

    fclose(fp);
    printf("Simulation complete. Data written to fdtd_1d_output.csv\n");
    return 0;
}
