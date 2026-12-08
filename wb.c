#include <stdlib.h>
#include "finite_field_arithmetic.h"
/* 
wb.c -- Task 3.3: Welch-Berlekamp, finding G and E from the received vector y.
*/
int wb_solve(ff_elem *G, ff_elem *E, const ff_elem *y, const ff_elem *a,
		size_t N, size_t n, uint32_t p){
	
	size_t e = (N-n)/2; /*maximal number of errors (task2)*/
	size_t nu = n+2 *e; /*nb of unknowns*/
	size_t cols = nu+1; /*colums of the augmented matrix [A|b] */
	
	ff_elem *A = malloc(N*cols* sizeof(ff_elem)); /* matrix */
	ff_elem *b = malloc(N*cols* sizeof(ff_elem));
	ff_elem *x = malloc(nu* sizeof(ff_elem)); /* solution*/
	size_t *pivotcol = malloc(nu* sizeof(size_t));

	/*Step 1: build A and b*/
	for(size_t i=0;i<N;i++){ /*columns of A*/
		ff_elem neg_y =ff_neg(y[i],p);
		ff_elem pw =1; /* a_i^k*/
		for(size_t k=0; k<n+e;k++){
			A[i*nu+k]=pw;
			pw = ff_mul(pw,a[i],p);
		}
		pw = 1;
		for(size_t k=0; k<e;k++){ /*columns of E*/
			A[i*nu + n + e +k] = ff_mul(neg_y,pw,p);
			pw = ff_mul(pw,a[i],p);
		}
		b[i] = ff_mul(y[i],pw,p); /*yi *ai^e*/
	}
	
	/* Step 2: use of the Gauss Pivot*/
	size_t row = 0;
	for(size_t j=0; j<nu && row <N;j++){
		size_t piv = row;
		while(piv<N && A[piv * nu +j]==0){
			piv++;
		}
		if(piv==N)
			continue;
		
		if(piv != row){
			for(size_t k = 0; k<nu;k++){
				ff_elem t = A[row*nu +k];
				A[row*nu +k] = A[piv*nu +k];
				A[piv*nu +k] = t;
			}
			ff_elem t = b[row];
			b[row] = b[piv];
			b[piv] = t;
		}
		
		ff_elem inv = ff_inv(A[row*nu+j],p);
		for(size_t r = row +1; r<N;r++){
			ff_elem neg_f = ff_neg(ff_mul(A[r*nu+j],inv,p),p);
			b[r] = ff_add(b[r],ff_mul(neg_f,b[row],p),p);
			for(size_t k =j; k<nu;k++){
				A[r*nu +k] = ff_add(A[r*nu+k],ff_mul(neg_f,A[row*nu+k],p),p);
			}
		}
		pivotcol[row] =j;
		row++;
	}

	/*Step 3: back substitution*/
	for(size_t k=0; k<nu;k++){
		x[k]=0;
	}
	for(int r =(int) row -1; r>=0;r--){
		size_t c = pivotcol[r];
		ff_elem s = b[r];
		for(size_t k = c +1;k<nu;k++){
			s = ff_add(s,ff_neg(ff_mul(A[r*nu+k],x[k],p),p),p);
			}
		x[c] = ff_div(s,A[r*nu+c],p);
		
	}
	for(size_t k =0; k<n+e;k++){
		G[k] = x[k];
	}
	for(size_t k = 0; k<e;k++){
		E[k] = x[n+e+k];
	}
	E[e]=1;
	
	free(A);
	free(b);
	free(x);
	free(pivotcol);
	return 0;
}
			
		
			
		
