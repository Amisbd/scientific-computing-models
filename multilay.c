#include <stdio.h> /* Adding in the same header files*/
#include <math.h>
#include "clib.h"

/* function prototype that states the function reflectance_stacks*/
float reflectance_stack(float lambda, int N); 

int main() /*Main porgram starts*/
{/*5 bilayers assigned the values 1,3,6,12,24*/
    int stacks[5] = { 1,3,6,12,24 }; /*integer array called stacks for 5 times*/
    int i, l;             /*To loop the array 2 integer variables declared*/
    FILE* fp;               /*file pointer*/
    float R;

    for (i = 0; i < 5; i++)   /*loops through the 5 values in stacks*/
    {
        char filename[30];  /*Creates the filenames*/
        sprintf(filename, "stack_%d.dat", stacks[i]);

        fp = fopen(filename, "w"); /*opens file*/
        printf("\nBilayers = %d\n", stacks[i]);
      
        for (l = 300; l <= 800; l += 10) /*Starts to loop over wavelength values in steps of 10nm*/
        {
            R = reflectance_stack((float)l, stacks[i]); /*converts wavelength to float*/
            fprintf(fp, "%d %f\n", l, R); /* writes wavelength and reflectance to output file*/
            /* print to terminal */
            printf("lambda = %d nm   R = %f\n", l, R);
        }

        fclose(fp); /*Closes file so data saved*/
    }
    /*prints so we know all files have been made*/
    printf("Data files written for all stacks\n");

    return 0;
}
/*Calculating reflectance*/
float reflectance_stack(float lambda, int N)
{
    float n0 = 1.0;  /*For air*/
    float nL = 1.38; /*For MgF2*/
    float nH = 2.1; /*For zirconium dioxide*/
    float ns = 1.5; /*For the glasss substrate*/

    float dL = 100.0; /*In nanometers*/
    float dH = 66.0; /*In nanometers*/

    /* Introduce variables for calculations*/
    float k0, hL, hH;
    float Y0, YL, YH, Ys;
    float cL, sL, cH, sH; /* Trigonometric functions*/

    fcomplex ML[2][2], MH[2][2]; /*ML is low index layer, MH is high index*/
    fcomplex Mbilayer[2][2];  /*Matrix for one complete bilayer*/
    fcomplex M[2][2]; /*Total transfer matrix for the whole multilayer stack*/
    fcomplex temp[2][2];   /*temporary matrix for repeated multiplication*/

    fcomplex num, den, r; /*Numerator, Denominator, reflection coefficient*/
    float R;

    int i;

    k0 = 2.0 * M_PI / lambda;

    hL = nL * dL;
    hH = nH * dH;

    /*In the reflectivity formula the other term cancels so set Y = n works*/
    Y0 = n0;
    YL = nL;
    YH = nH;
    Ys = ns;

    cL = cos(k0 * hL);
    sL = sin(k0 * hL);

    cH = cos(k0 * hH);
    sH = sin(k0 * hH);

      /* Matrix ML */
    ML[0][0] = complex(cL, 0.0);
    ML[0][1] = complex(0.0, sL / YL);
    ML[1][0] = complex(0.0, sL * YL);
    ML[1][1] = complex(cL, 0.0);

    /* Matrix MH */
    MH[0][0] = complex(cH, 0.0);
    MH[0][1] = complex(0.0, sH / YH);
    MH[1][0] = complex(0.0, sH * YH);
    MH[1][1] = complex(cH, 0.0);

    /* Bilayer matrix */
    /* Multiplies 2 layer matrices - one low index and one high index*/
    matmult(ML, MH, Mbilayer);

    /* Total matrix set to identity matrix*/
    /*Identity matrix*/
    M[0][0] = complex(1.0, 0.0);
    M[0][1] = complex(0.0, 0.0);
    M[1][0] = complex(0.0, 0.0);
    M[1][1] = complex(1.0, 0.0);

    /* Multiply N bilayers */

    for (i = 0; i < N; i++) /*Builds multiplication N times for N bilayers*/
    {
        matmult(M, Mbilayer, temp); /*multiply identity to bilayer matrix*/

        /*Result of temp set to M matrix to update */
        M[0][0] = temp[0][0];
        M[0][1] = temp[0][1];
        M[1][0] = temp[1][0];
        M[1][1] = temp[1][1];
    }

    /* Reflection coefficient */
    /* numerator: Y0*m11 + Y0*Ys*m12 - m21 - Ys*m22  */
    num = csub(
        csub(
            cadd(rcmult(Y0, M[0][0]), rcmult(Y0 * Ys, M[0][1])),
            M[1][0]
        ),
        rcmult(Ys, M[1][1])
    );

    /* denominator: Y0*m11 + Y0*Ys*m12 + m21 + Ys*m22*/
    den = cadd(
        cadd(
            cadd(rcmult(Y0, M[0][0]), rcmult(Y0 * Ys, M[0][1])),
            M[1][0]
        ),
        rcmult(Ys, M[1][1])
    );

    r = cdiv(num, den);

    /* Reflectance R = |r|^2 */
    R = ccabs(r) * ccabs(r);

    return R;
}
