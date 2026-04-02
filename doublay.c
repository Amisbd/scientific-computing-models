#include <stdio.h>
#include <math.h>
#include "clib.h"



float reflectance_bilayer(float lambda);

int main()
{
    int l;
    float R;
    FILE *fp;

    fp = fopen("d_spectrum.dat", "w");
    if (fp == NULL)
    {
        printf("Error opening d_spectrum.dat\n");
        return 1;
    }

    printf("Bilayer dielectric coating\n");
 
 
    for (l = 300; l <= 800; l += 10) /*Starts at 300nm and ends at 800nm*/
    {
        R = reflectance_bilayer((float) l);
        fprintf(fp, "%d\t%f\n", l, R);
        
    }

    fclose(fp); /*Saves and closes the file*/
    printf("\nData written to spectrum.dat\n");

    return 0;
}

float reflectance_bilayer(float lambda)
{
    float n0 = 1.0;  /*For air*/
    float nL = 1.38; /*For MgF2*/
    float nH = 2.1; /*For zirconium dioxide*/
    float ns = 1.5; /*For the glasss substrate*/

    float dL = 100.0; /*In nanometers*/
    float dH = 66.0; /*In nanometers*/

    float k0, hL, hH;
    float Y0, YL, YH, Ys;
    float cL, sL, cH, sH; /*Trigonometric functions*/

    fcomplex ML[2][2], MH[2][2], M[2][2]; /*ML is low index layer, MH is high index, M is total bilayer*/
    fcomplex num, den, r; /*Numerator, Denominator, reflection coefficient*/
    float R;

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

    matmult(ML, MH, M); /* Does the matrix multiplication of  matrix M = ML * MH */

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