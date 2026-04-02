/*   Include file for complex library clib.c  */

typedef struct FCOMPLEX { float r, i; } fcomplex;

extern fcomplex cadd(fcomplex, fcomplex);
extern fcomplex csub(fcomplex, fcomplex);
extern fcomplex cmult(fcomplex, fcomplex);
extern fcomplex complex(float, float);
extern fcomplex conjg(fcomplex);
extern fcomplex cdiv(fcomplex, fcomplex);
extern float ccabs(fcomplex);
extern fcomplex rcmult(float, fcomplex);
extern fcomplex(*matmult(fcomplex(*)[], fcomplex(*)[], fcomplex(*)[]))[];
extern fcomplex(*matcopy(fcomplex(*)[], fcomplex(*)[]))[];
