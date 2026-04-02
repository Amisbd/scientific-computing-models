/*-----------------------------------------------------*/
/*                                                     */
/*       Library of operations on complex numbers      */
/*                                                     */
/*-----------------------------------------------------*/

/*	Author:	ARN		*/
/*	File:	clib.c		*/

#include<math.h>

typedef struct FCOMPLEX { float r, i; } fcomplex;


fcomplex cadd(fcomplex a, fcomplex b)
{
    fcomplex c;
    c.r = a.r + b.r;
    c.i = a.i + b.i;
    return(c);
}

fcomplex csub(fcomplex a, fcomplex b)
{
    fcomplex c;
    c.r = a.r - b.r;
    c.i = a.i - b.i;
    return(c);
}

fcomplex cmult(fcomplex a, fcomplex b)
{
    fcomplex c;
    c.r = a.r * b.r - a.i * b.i;
    c.i = a.i * b.r + a.r * b.i;
    return(c);
}

fcomplex complex(float re, float im)
{
    fcomplex c;
    c.r = re;
    c.i = im;
    return(c);
}

fcomplex conjg(fcomplex z)
{
    fcomplex c;
    c.r = z.r;
    c.i = -z.i;
    return(c);
}

fcomplex cdiv(fcomplex a, fcomplex b)
{
    fcomplex c;
    float r, den;
    if (fabs(b.r) >= fabs(b.i))
    {
        r = b.i / b.r;
        den = b.r + r * b.i;
        c.r = (a.r + r * a.i) / den;
        c.i = (a.i - r * a.r) / den;
    }
    else
    {
        r = b.r / b.i;
        den = b.i + r * b.r;
        c.r = (a.r * r + a.i) / den;
        c.i = (a.i * r - a.r) / den;
    }
    return(c);
}



float ccabs(fcomplex z)
{
    float x, y, ans, temp;
    x = fabs(z.r);
    y = fabs(z.i);
    if (x == 0.0)
    {
        ans = y;
    }
    else
    {
        if (y == 0.0)
        {
            ans = x;
        }
        else
        {
            if (x > y)
            {
                temp = y / x;
                ans = x * sqrt(1.0 + temp * temp);
            }
            else
            {
                temp = x / y;
                ans = y * sqrt(1.0 + temp * temp);
            }
        }
    }
    return(ans);
}

fcomplex rcmult(float x, fcomplex a)
{
    fcomplex c;
    c.r = x * a.r;
    c.i = x * a.i;
    return(c);
}

fcomplex(*matmult(fcomplex(*m1)[2], fcomplex(*m2)[2], fcomplex(*m3)[2]))[]
    {
        short i, j, k;
        fcomplex ztemp;
        fcomplex complex(float, float);
        fcomplex cadd(fcomplex, fcomplex);
        fcomplex cmult(fcomplex, fcomplex);

        for (i = 0; i < 2; i++)
        {
            for (j = 0; j < 2; j++)
            {
                m3[i][j] = complex(0., 0.);
                for (k = 0; k < 2; k++)
                {
                    ztemp = cmult(m1[i][k], m2[k][j]);
                    m3[i][j] = cadd(m3[i][j], ztemp);
                }
            }
        }
        return(m3);
    }

    fcomplex(*matcopy(fcomplex(*m1)[2], fcomplex(*m2)[2]))[]
        {
            short i, j;
            for (i = 0; i < 2; i++)
            {
                for (j = 0; j < 2; j++)
                {
                    m2[i][j].r = m1[i][j].r;
                    m2[i][j].i = m1[i][j].i;
                }
            }
            return(m2);
        }
