
#include <stdio.h>
#include <math.h>  /*Needed for cos, sin and M_PI*/
#include "clib.h" /* For complex number operations*/


/* function takes float input and returns float */
float reflectance_single(float lambda);

int main()
{
    float lambda[3] = { 450.0, 550.0, 650.0 }; /*Stores 3 wavelengths*/
    float R; /*Reflectance*/
    int i, l;  /* i is for 3 wavelengths and l is for the sweep from 300 to 800*/
    FILE* fp;

    printf("Single layer dielectric coating\n");
  

    for (i = 0; i < 3; i++) /* Printing the 3 values with a loop */
    {
        R = reflectance_single(lambda[i]);
        printf("lambda = %6.1f nm   R = %f\n", lambda[i], R);
    }    

    fp = fopen("spectrum.dat", "w");
    if (fp == NULL)
    {
        printf("Error opening spectrum.dat\n"); /*For if file cannot open creates error message */
        return 1;
    }

    for (l = 300; l <= 800; l += 10) /*For full spectrum*/
    {
        R = reflectance_single((float)l);
        fprintf(fp, "%d\t%f\n", l, R);
        
    }

    fclose(fp); /* Saves and closes file*/
    printf("\nData written to spectrum.dat\n");

    return 0;
}

float reflectance_single(float lambda)
{
    float n0 = 1.0; /*Air*/
    float nL = 1.38;  /*MgF2 layer*/
    float ns = 1.5;  /* Glass substrate*/
    float dL = 100.0; /*Thickness of layer in nm*/

    float k0, hL, Y0, YL, Ys;  /*Used for calculations*/
    float c, s; /*To store cos and sin values*/

    fcomplex ML[2][2];
    fcomplex num, den, r; /*Numerator, denonminator, complex reflection coefficient*/
    float R;

    k0 = 2.0 * M_PI / lambda;
    hL = nL * dL;

    Y0 = n0;
    YL = nL;
    Ys = ns;

    c = cos(k0 * hL);
    s = sin(k0 * hL);

    /* layer matrix ML
       [ cos(k0 hL)         isin(k0 hL)/ YL    ]
       [ iYLsin(k0 hL)    cos(k0 hL)          ]
    */

    ML[0][0] = complex(c, 0.0);
    ML[0][1] = complex(0.0, s / YL);
    ML[1][0] = complex(0.0, s * YL);
    ML[1][1] = complex(c, 0.0);

    /* numerator:
       Y0*m11 + Y0*Ys*m12 - m21 - Ys*m22
    */
    num = csub(
        csub(
           cadd(rcmult(Y0, ML[0][0]), rcmult(Y0 * Ys, ML[0][1])),
            ML[1][0]
        ),
        rcmult(Ys, ML[1][1])
    );

    /* denominator:
       Y0*m11 + Y0*Ys*m12 + m21 + Ys*m22
    */
    den = cadd(
        cadd(
            cadd(rcmult(Y0, ML[0][0]), rcmult(Y0 * Ys, ML[0][1])),
            ML[1][0]
        ),
        rcmult(Ys, ML[1][1])
    );

    r = cdiv(num, den); /*Calculating complex reflectivity*/

    /* R = |r|^2 */
    R = ccabs(r) * ccabs(r);

    return R;
}