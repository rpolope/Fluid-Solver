#include "solver.h"
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <cmath>

void Solver::Init(unsigned N, float dt, float diff, float visc)
{
	this->dt = dt;
	this->diff = diff;
	this->visc = visc;
	this->N = N;
}
/*
----------------------------------------------------------------------
free/clear/allocate simulation data
----------------------------------------------------------------------
*/
void Solver::FreeData(void)
{
//TODO: Libera los buffers de memoria.
	free(u);
	free(v);
	free(dens);
	free(u_prev);
	free(v_prev);
	free(dens_prev);
}

void Solver::ClearData(void)
{
//TODO: Borra todo el contenido de los buffers
	memset(u, 0, sizeof(float) * (N + 2) * (N + 2));
	memset(v, 0, sizeof(float) * (N + 2) * (N + 2));
	memset(dens, 0, sizeof(float) * (N + 2) * (N + 2));
}

bool Solver::AllocateData(void)
{
//TODO:
//Reservamos memoria, en caso de fallo devlvemos false.
//Antes de devolver true, hay que limpiar la memoria reservada con un ClearData().
	
	u = (float*)malloc(sizeof(float) * (N + 2) * (N + 2));
	v = (float*)malloc(sizeof(float) * (N + 2) * (N + 2));
	dens = (float*)malloc(sizeof(float) * (N + 2) * (N + 2));

	u_prev = (float*)malloc(sizeof(float) * (N + 2) * (N + 2));
	v_prev = (float*)malloc(sizeof(float) * (N + 2) * (N + 2));
	dens_prev = (float*)malloc(sizeof(float) * (N + 2) * (N + 2));

	if (u != NULL && v != NULL && dens != NULL &&
		u_prev != NULL && v_prev != NULL && dens_prev != NULL)
	{
		ClearData();
		ClearPrevData();
		printf("Se ha reservado memoria y limpiado correctamente\n");
	}else 
	{
		printf("Error: no se pudo asignar memoria para alguno de los buffer\n");
		return false;
	}
}

void Solver::ClearPrevData() 
{
//TODO: Borra el contenido de los buffers _prev
	memset(u_prev, 0, sizeof(float) * (N + 2) * (N + 2));
	memset(v_prev, 0, sizeof(float) * (N + 2) * (N + 2));
	memset(dens_prev, 0, sizeof(float) * (N + 2) * (N + 2));
}

void Solver::AddDensity(unsigned x, unsigned y, float source)
{
//TODO: A�ade el valor de source al array de densidades. Ser�a interesante usar la macro: XY_TO_ARRAY
	dens_prev[XY_TO_ARRAY(x, y)] += source;
}

void Solver::AddVelocity(unsigned x, unsigned y, float forceX, float forceY)
{
//TODO: A�ade el valor de fuerza a sus respectivos arrays. Ser�a interesante usar la macro: XY_TO_ARRAY
	u_prev[XY_TO_ARRAY(x, y)] += forceX;
	v_prev[XY_TO_ARRAY(x, y)] += forceY;
}

void Solver::Solve()
{
	VelStep();
	DensStep();
}

void Solver::DensStep()
{
	AddSource(dens, dens_prev);			//Adding input density (dens_prev) to final density (dens).
	SWAP(dens_prev, dens)				//Swapping matrixes, because we want save the next result in dens, not in dens_prev.
	Diffuse(0, dens, dens_prev);		//Writing result in dens because we made the swap before. bi = dens_prev. The initial trash in dens matrix, doesnt matter, because it converges anyways.
	SWAP(dens_prev, dens)				//Swapping matrixes, because we want save the next result in dens, not in dens_prev.
	Advect(0, dens, dens_prev, u, v);	//Advect phase, result in dens.
}

void Solver::VelStep()
{
	AddSource(u, u_prev);
	AddSource(v, v_prev);
	SWAP (u_prev,u)			
	SWAP (v_prev, v)
	Diffuse(1, u, u_prev);  
	Diffuse(2, v, v_prev); 
	Project(u, v, u_prev, v_prev);		//Mass conserving.
	SWAP (u_prev,u)			
	SWAP (v_prev,v)
	Advect(1, u, u_prev, u_prev, v_prev);
	Advect(2, v, v_prev, u_prev, v_prev);
	Project(u, v, u_prev, v_prev);		//Mass conserving.
}

void Solver::AddSource(float * base, float * source)
{
//TODO: Teniendo en cuenta dt (Delta Time), incrementar el array base con nuestro source. Esto sirve tanto para a�adir las nuevas densidades como las nuevas fuerzas.
	FOR_EACH_CELL
		base[XY_TO_ARRAY(i, j)] += dt * source[XY_TO_ARRAY(i, j)];
	END_FOR
}


void Solver::SetBounds(int b, float * x)
{
/*TODO:
Input b: 0, 1 or 2.
	0: borders = same value than the inner value.
	1: x axis borders inverted, y axis equal.
	2: y axis borders inverted, x axis equal.
	Corner values allways are mean value between associated edges.
*/
	switch (b) {
		case 0:
			for (int j = 1; j <= N; j++) {
				x[XY_TO_ARRAY(0, j)]     = x[XY_TO_ARRAY(1, j)];   // Borde superior
				x[XY_TO_ARRAY(j, 0)]     = x[XY_TO_ARRAY(j, 1)];   // Borde derecho
				x[XY_TO_ARRAY(N+1, j)]   = x[XY_TO_ARRAY(N, j)];   // Borde inferior
				x[XY_TO_ARRAY(j, N + 1)] = x[XY_TO_ARRAY(j, N)];   // Borde izquierdo
			}
			break;

		case 1:
			for (int j = 1; j <= N; j++) {
				x[XY_TO_ARRAY(0, j)]     = x[XY_TO_ARRAY(1, j)];   // Borde superior
				x[XY_TO_ARRAY(j, 0)]     = -x[XY_TO_ARRAY(j, 1)];  // Borde izquierdo
				x[XY_TO_ARRAY(N + 1, j)] = x[XY_TO_ARRAY(N, j)];   // Borde inferior
				x[XY_TO_ARRAY(j, N + 1)] = -x[XY_TO_ARRAY(j, N)];  // Borde derecho
			}
			break;
			
		case 2:
			for (int j = 1; j <= N; j++) {
				x[XY_TO_ARRAY(0, j)]     = -x[XY_TO_ARRAY(1, j)];  // Borde superior
				x[XY_TO_ARRAY(j, 0)] = x[XY_TO_ARRAY(j, 1)];       // Borde derecho
				x[XY_TO_ARRAY(N + 1, j)] = -x[XY_TO_ARRAY(N, j)];  // Borde inferior
				x[XY_TO_ARRAY(j, N + 1)] = x[XY_TO_ARRAY(j, N)];   // Borde izquierdo
			}
			break;

		default: 
			x[XY_TO_ARRAY(0, 0)]         = 0.5 * (x[XY_TO_ARRAY(0, 1)] + x[XY_TO_ARRAY(1, 0)]);
			x[XY_TO_ARRAY(0, N + 1)]     = 0.5 * (x[XY_TO_ARRAY(0, N)] + x[XY_TO_ARRAY(1, N + 1)]);
			x[XY_TO_ARRAY(N + 1, 0)]     = 0.5 * (x[XY_TO_ARRAY(N, 0)] + x[XY_TO_ARRAY(N + 1, 1)]);
			x[XY_TO_ARRAY(N + 1, N + 1)] = 0.5 * (x[XY_TO_ARRAY(N + 1, N)] + x[XY_TO_ARRAY(N, N + 1)]);
			break;
	}
}

/*
https://www.youtube.com/watch?v=62_RUX_hrT4
https://es.wikipedia.org/wiki/M%C3%A9todo_de_Gauss-Seidel <- Soluci�n de valores independientes.
Despreciando posibles valores de x no contiguos, se simplifica mucho. Mirar diapositivas y la soluci�n de Gauss Seidel de t�rminos independientes.
Gauss Seidel -> Matrix x and x0
*/
void Solver::LinSolve(int b, float * x, float * x0, float aij, float aii)
{
//TODO: Se recomienda usar FOR_EACH_CELL, END_FOR y XY_TO_ARRAY.
	for (int iter = 0 ; iter < 20 ; iter++)
	{
		FOR_EACH_CELL
			float sum = x[XY_TO_ARRAY(i - 1, j)] + x[XY_TO_ARRAY(i + 1, j)] + x[XY_TO_ARRAY(i, j - 1)] + x[XY_TO_ARRAY(i, j + 1)];
			x[XY_TO_ARRAY(i, j)] = (x0[XY_TO_ARRAY(i, j)] + aij * (sum)) / aii;
		END_FOR
	}
	
	SetBounds(b, x);
}

/*
Nuestra funci�n de difusi�n solo debe resolver el sistema de ecuaciones simplificado a las celdas contiguas de la casilla que queremos resolver,
por lo que solo con la entrada de dos valores, debemos poder obtener el resultado.
*/
void Solver::Diffuse(int b, float* x, float* x0)
{
	//TODO: Solo necesitaremos pasar dos parámetros a nuestro resolutor de sistemas de ecuaciones de Gauss Seidel. Calculamos dichos valores y llamamos a la resolución del sistema.
	float h = 1.0f / N;
	float aij;
	if (b == 0)
		aij = (diff * dt) / (h * h);
	else
		aij = (visc * dt) / (h * h);

	float aii = 4 * aij + 1.0f;
	LinSolve(b, x, x0, aij, aii);
}

/*
d is overwrited with the initial d0 data and affected by the u & v vectorfield.
Hay que tener en cuenta que el centro de las casillas representa la posición entera dentro de la casilla, por lo que los bordes estan
en las posiciones x,5.
*/

float Solver::BilinearInterpolation(float* d0, float x, float y) {
	int x1 = floor(x);
	int y1 = floor(y);
	int x2 = x1 + 1;
	int y2 = y1 + 1;

	if (x2 < 0) x2 = 0;
	else if (x2 >= N + 2) x2 = N + 1;
	if (y2 < 0) y2 = 0;
	else if (y2 >= N + 2) y2 = N + 1;

	float d11 = d0[XY_TO_ARRAY(x1, y1)];
	float d12 = d0[XY_TO_ARRAY(x1, y2)];
	float d21 = d0[XY_TO_ARRAY(x2, y1)];
	float d22 = d0[XY_TO_ARRAY(x2, y2)];

	float d_interpol = 0.0f;

	// Si es la esquina inferior derecha se mantiene el valor antiguo
	if (x1 == x2 && y1 == y2)
	{
		d_interpol = d0[XY_TO_ARRAY(x1, y1)];
	}
	// Si x1 cae en el borde derecho se interpola con solo el valor de la celda contigua vertical
	else if (x1 == x2)
	{
		d_interpol = d11 + (d12 - d11) / (y2 - y1) * (y - y1);
	}
	// Si y1 cae en el borde inferior se interpola con solo el valor de la celda contigua horizontal
	else if (y1 == y2)
	{
		d_interpol = d21 + (d22 - d21) / (x2 - x1) * (x - x1);
	}
	// Si cae en una celda dentro de la matriz con rango [0,N] se hace la interpolación bilineal
	else
	{
		d_interpol = (d11 * (x2 - x) * (y2 - y) +
			d21 * (x - x1) * (y2 - y) +
			d12 * (x2 - x) * (y - y1) +
			d22 * (x - x1) * (y - y1)) / ((x2 - x1) * (y2 - y1));
	}

	return d_interpol;
}


void Solver::Advect(int b, float* d, float* d0, float* u, float* v)
{
	FOR_EACH_CELL

		float x0 = i - u[XY_TO_ARRAY(i, j)] * dt * N;
		float y0 = j - v[XY_TO_ARRAY(i, j)] * dt * N;

		if (x0 < 0) x0 = 0;
		else if (x0 >= N + 2) x0 = N + 1;
		if (y0 < 0) y0 = 0;
		else if (y0 >= N + 2) y0 = N + 1;

		d[XY_TO_ARRAY(i, j)] = BilinearInterpolation(d0, x0, y0);

	END_FOR
}

/*
Se encarga de estabilizar el fluido y hacerlo conservativo de masa. Se usa solo en las matrices de velocidades.
No necesaria implementaci�n por su complejidad.
*/
void Solver::Project(float * u, float * v, float * p, float * div)
{
	int i, j;

	FOR_EACH_CELL
		div[XY_TO_ARRAY(i, j)] = -0.5f*(u[XY_TO_ARRAY(i + 1, j)] - u[XY_TO_ARRAY(i - 1, j)] + v[XY_TO_ARRAY(i, j + 1)] - v[XY_TO_ARRAY(i, j - 1)]) / N;
		p[XY_TO_ARRAY(i, j)] = 0;
	END_FOR
	SetBounds(0, div);
	SetBounds(0, p);

	LinSolve(0, p, div, 1, 4);

	//Aproximamos: Laplaciano de q a su gradiente.
	FOR_EACH_CELL
		u[XY_TO_ARRAY(i, j)] -= 0.5f*N*(p[XY_TO_ARRAY(i + 1, j)] - p[XY_TO_ARRAY(i - 1, j)]);
		v[XY_TO_ARRAY(i, j)] -= 0.5f*N*(p[XY_TO_ARRAY(i, j + 1)] - p[XY_TO_ARRAY(i, j - 1)]);
	END_FOR
	SetBounds(1, u);
	SetBounds(2, v);
}