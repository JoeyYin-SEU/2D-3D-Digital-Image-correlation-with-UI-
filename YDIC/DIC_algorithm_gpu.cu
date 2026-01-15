
#include "cuda_runtime.h"
#include "device_launch_parameters.h"
#include"cufft.h"
#include <vector>
#include <cuda_fp16.h>
#include <math_functions.h> 
#include "..\\Format_Document.h"
#include "DIC_IMAGE.h"
#ifndef __CUDACC__
#define __CUDACC__
#endif // !__CUDACC__
#define M_PI    3.14159265358979323846
#define sub_R 10
#define HANDLE_ERROR(err) (HandleError(err, __FILE__, __LINE__))

static void HandleError(cudaError_t err, const char* file, int line) {
    if (err != cudaSuccess) {
        fprintf(stderr, "Error %d: \"%s\" in %s at line %d\n", int(err), cudaGetErrorString(err), file, line);
        exit(int(err));
    }
}
__global__ void fft_Div_V_float(cufftComplex* P1, cufftComplex* P2, int wid, int wid2, int hei)
{
    int tid = blockIdx.x * blockDim.x + threadIdx.x;
    if (tid >= (wid2) * (hei))
    {
        return;
    }
    int temp_x = tid / hei;
	if (temp_x >= (wid2))
	{
		return;
	}
    float d = cuCabsf(P2[temp_x]);
    P1[tid].x = P1[tid].x / d / ((float)(wid));
    P1[tid].y = P1[tid].y / d / ((float)(wid));
}
__global__ void fft_Div_H_float(cufftComplex* P1, cufftComplex* P2, int wid, int hei, int hei2)
{
    int tid = blockIdx.x * blockDim.x + threadIdx.x;
    if (tid >= (wid) * (hei2))
    {
        return;
    }
    int temp_y = tid % hei2;
    float d = cuCabsf(P2[temp_y]);
    P1[tid].x = P1[tid].x / d / ((float)(hei));
    P1[tid].y = P1[tid].y / d / ((float)(hei));
}

//__global__ void Get_mean_float(float* img_mat, Mean_struct* mean_matrix, int wid, int hei, int window_R, int Step, Window_Cross_type cross)
//{
//	int tid = blockIdx.x * blockDim.x + threadIdx.x;
//	int j = tid / (hei);
//	int i = tid % (hei);
//	if (j < 0 || i < 0 || j >= (wid) || i >= (hei))
//	{
//		return;
//	}
//	int tid_self = i * wid + j;
//	mean_matrix[tid_self].mean_val = NAN;
//	mean_matrix[tid_self].valid = false;
//
//	if ((j < window_R) || (i < window_R) || (j >= (wid - window_R)) || (i >= (hei - window_R)))
//	{
//		return;
//	}
//	float mean_value = 0;
//	float Num_weight = 0;
//	int dual_R = window_R * window_R;
//
//	for (int pp = -window_R; pp < window_R + 1; ++pp)
//	{
//		for (int qq = -window_R; qq < window_R + 1; ++qq)
//		{
//			if (cross == Window_Cross_type::Circle_type)
//			{
//				if ((pp * pp + qq * qq) <= dual_R)
//				{
//					Num_weight += 1.0;
//				}
//			}
//			if (cross == Window_Cross_type::Square_type)
//			{
//				Num_weight += 1.0;
//			}
//		}
//	}
//
//	for (int pp = i - window_R; pp < i + window_R + 1; ++pp)
//	{
//		for (int qq = j - window_R; qq < j + window_R + 1; ++qq)
//		{
//			if (cross == Window_Cross_type::Circle_type)
//			{
//				if (((pp - i) * (pp - i) + (qq - j) * (qq - j)) <= dual_R)
//				{
//					mean_value += img_mat[pp + qq * hei];
//				}
//			}
//			if (cross == Window_Cross_type::Square_type)
//			{
//				mean_value += img_mat[pp + qq * hei];
//			}
//		}
//	}
//	mean_value /= Num_weight;
//	mean_matrix[tid_self].mean_val = mean_value;
//	mean_matrix[tid_self].valid = true;
//}

__global__ void Get_bicvar_float(float* fft_matrix, InterpCoef_struct* bic_var, int wid, int hei, Interpolation_method interp)
{
    int tid = blockIdx.x * blockDim.x + threadIdx.x;
    int j = tid / (hei);
    int i = tid % (hei);

	if ((j < 0) || (i < 0) || (j >= ((wid))) || (i >= ((hei))))
	{
		return;
	}
	int tid_self = i * wid + j;
	switch (interp)
	{
	case Neareast_Interpolation:
	{
		if ((j < 1) || (i < 1) || (j >= ((wid)-1)) || (i >= ((hei)-1)))
		{
			bic_var[tid_self].valid = false;
			for (int p = 0; p < 6; p++)
			{
				for (int q = 0; q < 6; q++)
				{
					bic_var[tid_self].InterpCoef_mat(p, q) = 0;
				}
			}
			return;
		}
		bic_var[tid_self].valid = true;
		bic_var[tid_self].InterpCoef_mat(1, 0) = 1.0 * fft_matrix[i + 1 + j * hei] - 1.0 * fft_matrix[i + j * hei];
		bic_var[tid_self].InterpCoef_mat(0, 1) = 1.0 * fft_matrix[i + (j + 1) * hei] - 1.0 * fft_matrix[i + j * hei];
	}
		break;
	case Liner_Interpolation:
	{
		if ((j < 1) || (i < 1) || (j >= ((wid)-1)) || (i >= ((hei)-1)))
		{
			bic_var[tid_self].valid = false;
			for (int p = 0; p < 6; p++)
			{
				for (int q = 0; q < 6; q++)
				{
					bic_var[tid_self].InterpCoef_mat(p, q) = 0;
				}
			}
			return;
		}
		bic_var[tid_self].valid = true;
		bic_var[tid_self].InterpCoef_mat(0, 0) = 1.0 * fft_matrix[i + j * hei];
		bic_var[tid_self].InterpCoef_mat(1, 0) = 1.0 * fft_matrix[i + 1 + j * hei] - 1.0 * fft_matrix[i + j * hei];
		bic_var[tid_self].InterpCoef_mat(0, 1) = 1.0 * fft_matrix[i + (j + 1) * hei] - 1.0 * fft_matrix[i + j * hei];
		bic_var[tid_self].InterpCoef_mat(1, 1) = 1.0 * fft_matrix[i + 1 + (j + 1) * hei] - 1.0 * fft_matrix[i + 1 + j * hei]
			- 1.0 * fft_matrix[i + (j + 1) * hei] + 1.0 * fft_matrix[i + j * hei];
	}
		break;
	case Cubic_Interpolation:
	{
		if ((j < 1) || (i < 1) || (j >= ((wid)-2)) || (i >= ((hei)-2)))
		{
			bic_var[tid_self].valid = false;
			for (int p = 0; p < 6; p++)
			{
				for (int q = 0; q < 6; q++)
				{
					bic_var[tid_self].InterpCoef_mat(p, q) = 0;
				}
			}
			return;
		}
		bic_var[tid_self].valid = true;
		bic_var[tid_self].InterpCoef_mat(0, 0) = 1.0 * fft_matrix[(i)+(j)*hei];
		bic_var[tid_self].InterpCoef_mat(1, 0) = 0.5 * fft_matrix[(i + 1) + (j)*hei] - 0.5 * fft_matrix[(i - 1) + (j)*hei];
		bic_var[tid_self].InterpCoef_mat(2, 0) = 1.0 * fft_matrix[(i - 1) + (j)*hei] - 2.5 * fft_matrix[(i)+(j)*hei] + 2.0 * fft_matrix[(i + 1) + (j)*hei] - 0.5 * fft_matrix[(i + 2) + (j)*hei];
		bic_var[tid_self].InterpCoef_mat(3, 0) = 1.5 * fft_matrix[(i)+(j)*hei] - 0.5 * fft_matrix[(i - 1) + (j)*hei] - 1.5 * fft_matrix[(i + 1) + (j)*hei] + 0.5 * fft_matrix[(i + 2) + (j)*hei];
		bic_var[tid_self].InterpCoef_mat(0, 1) = 0.5 * fft_matrix[(i)+(j + 1) * hei] - 0.5 * fft_matrix[(i)+(j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(1, 1) = 0.25 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.25 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.25 * fft_matrix[(i + 1) + (j - 1) * hei] + 0.25 * fft_matrix[(i + 1) + (j + 1) * hei];
		bic_var[tid_self].InterpCoef_mat(2, 1) = 0.5 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.5 * fft_matrix[(i - 1) + (j - 1) * hei] + 1.25 * fft_matrix[(i)+(j - 1) * hei] - 1.25 * fft_matrix[(i)+(j + 1) * hei] - 1.0 * fft_matrix[(i + 1) + (j - 1) * hei] + 1.0 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.25 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.25 * fft_matrix[(i + 2) + (j + 1) * hei];
		bic_var[tid_self].InterpCoef_mat(3, 1) = 0.25 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.25 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.75 * fft_matrix[(i)+(j - 1) * hei] + 0.75 * fft_matrix[(i)+(j + 1) * hei] + 0.75 * fft_matrix[(i + 1) + (j - 1) * hei] - 0.75 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.25 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.25 * fft_matrix[(i + 2) + (j + 1) * hei];
		bic_var[tid_self].InterpCoef_mat(0, 2) = 1.0 * fft_matrix[(i)+(j - 1) * hei] - 2.5 * fft_matrix[(i)+(j)*hei] + 2.0 * fft_matrix[(i)+(j + 1) * hei] - 0.5 * fft_matrix[(i)+(j + 2) * hei];
		bic_var[tid_self].InterpCoef_mat(1, 2) = 1.25 * fft_matrix[(i - 1) + (j)*hei] - 0.5 * fft_matrix[(i - 1) + (j - 1) * hei] - 1.0 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.25 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.5 * fft_matrix[(i + 1) + (j - 1) * hei] - 1.25 * fft_matrix[(i + 1) + (j)*hei] + 1.0 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.25 * fft_matrix[(i + 1) + (j + 2) * hei];
		bic_var[tid_self].InterpCoef_mat(2, 2) = 1.0 * fft_matrix[(i - 1) + (j - 1) * hei] - 2.5 * fft_matrix[(i - 1) + (j)*hei] + 2.0 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.5 * fft_matrix[(i - 1) + (j + 2) * hei] - 2.5 * fft_matrix[(i)+(j - 1) * hei] + 6.25 * fft_matrix[(i)+(j)*hei] - 5.0 * fft_matrix[(i)+(j + 1) * hei] + 1.25 * fft_matrix[(i)+(j + 2) * hei] + 2.0 * fft_matrix[(i + 1) + (j - 1) * hei] - 5.0 * fft_matrix[(i + 1) + (j)*hei] + 4.0 * fft_matrix[(i + 1) + (j + 1) * hei] - 1.0 * fft_matrix[(i + 1) + (j + 2) * hei] - 0.5 * fft_matrix[(i + 2) + (j - 1) * hei] + 1.25 * fft_matrix[(i + 2) + (j)*hei] - 1.0 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.25 * fft_matrix[(i + 2) + (j + 2) * hei];
		bic_var[tid_self].InterpCoef_mat(3, 2) = 1.25 * fft_matrix[(i - 1) + (j)*hei] - 0.5 * fft_matrix[(i - 1) + (j - 1) * hei] - 1.0 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.25 * fft_matrix[(i - 1) + (j + 2) * hei] + 1.5 * fft_matrix[(i)+(j - 1) * hei] - 3.75 * fft_matrix[(i)+(j)*hei] + 3.0 * fft_matrix[(i)+(j + 1) * hei] - 0.75 * fft_matrix[(i)+(j + 2) * hei] - 1.5 * fft_matrix[(i + 1) + (j - 1) * hei] + 3.75 * fft_matrix[(i + 1) + (j)*hei] - 3.0 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.75 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.5 * fft_matrix[(i + 2) + (j - 1) * hei] - 1.25 * fft_matrix[(i + 2) + (j)*hei] + 1.0 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.25 * fft_matrix[(i + 2) + (j + 2) * hei];
		bic_var[tid_self].InterpCoef_mat(0, 3) = 1.5 * fft_matrix[(i)+(j)*hei] - 0.5 * fft_matrix[(i)+(j - 1) * hei] - 1.5 * fft_matrix[(i)+(j + 1) * hei] + 0.5 * fft_matrix[(i)+(j + 2) * hei];
		bic_var[tid_self].InterpCoef_mat(1, 3) = 0.25 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.75 * fft_matrix[(i - 1) + (j)*hei] + 0.75 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.25 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.25 * fft_matrix[(i + 1) + (j - 1) * hei] + 0.75 * fft_matrix[(i + 1) + (j)*hei] - 0.75 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.25 * fft_matrix[(i + 1) + (j + 2) * hei];
		bic_var[tid_self].InterpCoef_mat(2, 3) = 1.5 * fft_matrix[(i - 1) + (j)*hei] - 0.5 * fft_matrix[(i - 1) + (j - 1) * hei] - 1.5 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.5 * fft_matrix[(i - 1) + (j + 2) * hei] + 1.25 * fft_matrix[(i)+(j - 1) * hei] - 3.75 * fft_matrix[(i)+(j)*hei] + 3.75 * fft_matrix[(i)+(j + 1) * hei] - 1.25 * fft_matrix[(i)+(j + 2) * hei] - 1.0 * fft_matrix[(i + 1) + (j - 1) * hei] + 3.0 * fft_matrix[(i + 1) + (j)*hei] - 3.0 * fft_matrix[(i + 1) + (j + 1) * hei] + 1.0 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.25 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.75 * fft_matrix[(i + 2) + (j)*hei] + 0.75 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.25 * fft_matrix[(i + 2) + (j + 2) * hei];
		bic_var[tid_self].InterpCoef_mat(3, 3) = 0.25 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.75 * fft_matrix[(i - 1) + (j)*hei] + 0.75 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.25 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.75 * fft_matrix[(i)+(j - 1) * hei] + 2.25 * fft_matrix[(i)+(j)*hei] - 2.25 * fft_matrix[(i)+(j + 1) * hei] + 0.75 * fft_matrix[(i)+(j + 2) * hei] + 0.75 * fft_matrix[(i + 1) + (j - 1) * hei] - 2.25 * fft_matrix[(i + 1) + (j)*hei] + 2.25 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.75 * fft_matrix[(i + 1) + (j + 2) * hei] - 0.25 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.75 * fft_matrix[(i + 2) + (j)*hei] - 0.75 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.25 * fft_matrix[(i + 2) + (j + 2) * hei];
	}
		break;
	case Quintic_Interpolation:
	{
		if ((j < 2) || (i < 2) || (j >= ((wid)-3)) || (i >= ((hei)-3)))
		{
			bic_var[tid_self].valid = false;
			for (int p = 0; p < 6; p++)
			{
				for (int q = 0; q < 6; q++)
				{
					bic_var[tid_self].InterpCoef_mat(p, q) = 0;
				}
			}
			return;
		}
		bic_var[tid_self].valid = true;
		bic_var[tid_self].InterpCoef_mat(0, 0) = 0.00006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.001805555555555556 * fft_matrix[(i - 1) + (j - 2) * hei] + 0.001805555555555556 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.004583333333333333 * fft_matrix[(i - 2) + (j)*hei] + 0.1191666666666667 * fft_matrix[(i - 1) + (j)*hei] + 0.3025 * fft_matrix[(i)+(j)*hei] + 0.1191666666666667 * fft_matrix[(i + 1) + (j)*hei] + 0.004583333333333333 * fft_matrix[(i + 2) + (j)*hei] + 0.001805555555555556 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.04694444444444444 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.004583333333333333 * fft_matrix[(i)+(j - 2) * hei] + 0.1191666666666667 * fft_matrix[(i)+(j + 1) * hei] + 0.04694444444444444 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.001805555555555556 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.00006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.001805555555555556 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.004583333333333333 * fft_matrix[(i)+(j + 2) * hei] + 0.001805555555555556 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.00006944444444444444 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.001805555555555556 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.00006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.001805555555555556 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.04694444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.1191666666666667 * fft_matrix[(i)+(j - 1) * hei] + 0.04694444444444444 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(1, 0) = 0.009027777777777778 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.003472222222222222 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.0003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.02291666666666667 * fft_matrix[(i - 2) + (j)*hei] - 0.2291666666666667 * fft_matrix[(i - 1) + (j)*hei] + 0.2291666666666667 * fft_matrix[(i + 1) + (j)*hei] + 0.02291666666666667 * fft_matrix[(i + 2) + (j)*hei] - 0.009027777777777778 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.09027777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.09027777777777778 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.009027777777777778 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.0003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.003472222222222222 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.0003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.0003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.009027777777777778 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.09027777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.09027777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(2, 0) = 0.0006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.001388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] + 0.01805555555555556 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.04583333333333333 * fft_matrix[(i - 2) + (j)*hei] + 0.09166666666666667 * fft_matrix[(i - 1) + (j)*hei] - 0.275 * fft_matrix[(i)+(j)*hei] + 0.09166666666666667 * fft_matrix[(i + 1) + (j)*hei] + 0.04583333333333333 * fft_matrix[(i + 2) + (j)*hei] + 0.01805555555555556 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.03611111111111111 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.004166666666666667 * fft_matrix[(i)+(j - 2) * hei] - 0.1083333333333333 * fft_matrix[(i)+(j + 1) * hei] + 0.03611111111111111 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.01805555555555556 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.0006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.001388888888888889 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.004166666666666667 * fft_matrix[(i)+(j + 2) * hei] + 0.001388888888888889 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.001388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.01805555555555556 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.03611111111111111 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.1083333333333333 * fft_matrix[(i)+(j - 1) * hei] + 0.03611111111111111 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(3, 0) = 0.001388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.0006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.01805555555555556 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.04583333333333333 * fft_matrix[(i - 2) + (j)*hei] + 0.09166666666666667 * fft_matrix[(i - 1) + (j)*hei] - 0.09166666666666667 * fft_matrix[(i + 1) + (j)*hei] + 0.04583333333333333 * fft_matrix[(i + 2) + (j)*hei] - 0.01805555555555556 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.03611111111111111 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.03611111111111111 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.01805555555555556 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.0006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.001388888888888889 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.001388888888888889 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.001388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.01805555555555556 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.03611111111111111 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.03611111111111111 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(4, 0) = 0.0003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.001388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] + 0.009027777777777778 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.02291666666666667 * fft_matrix[(i - 2) + (j)*hei] - 0.09166666666666667 * fft_matrix[(i - 1) + (j)*hei] + 0.1375 * fft_matrix[(i)+(j)*hei] - 0.09166666666666667 * fft_matrix[(i + 1) + (j)*hei] + 0.02291666666666667 * fft_matrix[(i + 2) + (j)*hei] + 0.009027777777777778 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.03611111111111111 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.002083333333333333 * fft_matrix[(i)+(j - 2) * hei] + 0.05416666666666667 * fft_matrix[(i)+(j + 1) * hei] - 0.03611111111111111 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.009027777777777778 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.0003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.001388888888888889 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.002083333333333333 * fft_matrix[(i)+(j + 2) * hei] - 0.001388888888888889 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.0003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.001388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.0003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.009027777777777778 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.03611111111111111 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.05416666666666667 * fft_matrix[(i)+(j - 1) * hei] - 0.03611111111111111 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(5, 0) = 0.0003472222222222222 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.00006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.009027777777777778 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.001805555555555556 * fft_matrix[(i + 3) + (j - 1) * hei] - 0.004583333333333333 * fft_matrix[(i - 2) + (j)*hei] + 0.02291666666666667 * fft_matrix[(i - 1) + (j)*hei] - 0.04583333333333333 * fft_matrix[(i)+(j)*hei] + 0.04583333333333333 * fft_matrix[(i + 1) + (j)*hei] - 0.02291666666666667 * fft_matrix[(i + 2) + (j)*hei] + 0.004583333333333333 * fft_matrix[(i + 3) + (j)*hei] - 0.001805555555555556 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.009027777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.0006944444444444444 * fft_matrix[(i)+(j - 2) * hei] - 0.01805555555555556 * fft_matrix[(i)+(j + 1) * hei] + 0.01805555555555556 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.009027777777777778 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.001805555555555556 * fft_matrix[(i + 3) + (j + 1) * hei] - 0.00006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.0003472222222222222 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.0006944444444444444 * fft_matrix[(i)+(j + 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] - 0.0003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.00006944444444444444 * fft_matrix[(i + 3) + (j + 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.0003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.00006944444444444444 * fft_matrix[(i + 3) + (j - 2) * hei] - 0.001805555555555556 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.009027777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.01805555555555556 * fft_matrix[(i)+(j - 1) * hei] + 0.01805555555555556 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(0, 1) = 0.003472222222222222 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.009027777777777778 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.0003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.09027777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.02291666666666667 * fft_matrix[(i)+(j - 2) * hei] + 0.2291666666666667 * fft_matrix[(i)+(j + 1) * hei] + 0.09027777777777778 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.0003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.009027777777777778 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.02291666666666667 * fft_matrix[(i)+(j + 2) * hei] + 0.009027777777777778 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.0003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.009027777777777778 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.0003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.09027777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.2291666666666667 * fft_matrix[(i)+(j - 1) * hei] - 0.09027777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(1, 1) = 0.001736111111111111 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.01736111111111111 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.01736111111111111 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.01736111111111111 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.1736111111111111 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.1736111111111111 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.01736111111111111 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.001736111111111111 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.01736111111111111 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.01736111111111111 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.001736111111111111 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.01736111111111111 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.001736111111111111 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.01736111111111111 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.1736111111111111 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.1736111111111111 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(2, 1) = 0.03472222222222222 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.006944444444444444 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.03472222222222222 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.06944444444444444 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.02083333333333333 * fft_matrix[(i)+(j - 2) * hei] - 0.2083333333333333 * fft_matrix[(i)+(j + 1) * hei] + 0.06944444444444444 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.03472222222222222 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.02083333333333333 * fft_matrix[(i)+(j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.03472222222222222 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.06944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.2083333333333333 * fft_matrix[(i)+(j - 1) * hei] - 0.06944444444444444 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(3, 1) = 0.003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.03472222222222222 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.03472222222222222 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.06944444444444444 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.06944444444444444 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.03472222222222222 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.03472222222222222 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.06944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.06944444444444444 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(4, 1) = 0.006944444444444444 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.001736111111111111 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.01736111111111111 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.01736111111111111 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.06944444444444444 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.01041666666666667 * fft_matrix[(i)+(j - 2) * hei] + 0.1041666666666667 * fft_matrix[(i)+(j + 1) * hei] - 0.06944444444444444 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.01736111111111111 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.001736111111111111 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.01041666666666667 * fft_matrix[(i)+(j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.001736111111111111 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.001736111111111111 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.01736111111111111 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.06944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.1041666666666667 * fft_matrix[(i)+(j - 1) * hei] + 0.06944444444444444 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(5, 1) = 0.0003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.001736111111111111 * fft_matrix[(i - 1) + (j - 2) * hei] + 0.01736111111111111 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.003472222222222222 * fft_matrix[(i + 3) + (j - 1) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.01736111111111111 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.003472222222222222 * fft_matrix[(i)+(j - 2) * hei] - 0.03472222222222222 * fft_matrix[(i)+(j + 1) * hei] + 0.03472222222222222 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.01736111111111111 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.003472222222222222 * fft_matrix[(i + 3) + (j + 1) * hei] - 0.0003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.001736111111111111 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.003472222222222222 * fft_matrix[(i)+(j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 1) + (j + 2) * hei] - 0.001736111111111111 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.0003472222222222222 * fft_matrix[(i + 3) + (j + 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.001736111111111111 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.0003472222222222222 * fft_matrix[(i + 3) + (j - 2) * hei] + 0.003472222222222222 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.01736111111111111 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.03472222222222222 * fft_matrix[(i)+(j - 1) * hei] - 0.03472222222222222 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(0, 2) = 0.0006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.01805555555555556 * fft_matrix[(i - 1) + (j - 2) * hei] + 0.001388888888888889 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.004166666666666667 * fft_matrix[(i - 2) + (j)*hei] - 0.1083333333333333 * fft_matrix[(i - 1) + (j)*hei] - 0.275 * fft_matrix[(i)+(j)*hei] - 0.1083333333333333 * fft_matrix[(i + 1) + (j)*hei] - 0.004166666666666667 * fft_matrix[(i + 2) + (j)*hei] + 0.001388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.03611111111111111 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.04583333333333333 * fft_matrix[(i)+(j - 2) * hei] + 0.09166666666666667 * fft_matrix[(i)+(j + 1) * hei] + 0.03611111111111111 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.001388888888888889 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.0006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.01805555555555556 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.04583333333333333 * fft_matrix[(i)+(j + 2) * hei] + 0.01805555555555556 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.01805555555555556 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.001388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.03611111111111111 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.09166666666666667 * fft_matrix[(i)+(j - 1) * hei] + 0.03611111111111111 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(1, 2) = 0.006944444444444444 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.03472222222222222 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.02083333333333333 * fft_matrix[(i - 2) + (j)*hei] + 0.2083333333333333 * fft_matrix[(i - 1) + (j)*hei] - 0.2083333333333333 * fft_matrix[(i + 1) + (j)*hei] - 0.02083333333333333 * fft_matrix[(i + 2) + (j)*hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.06944444444444444 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.06944444444444444 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.03472222222222222 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.03472222222222222 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.03472222222222222 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.06944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.06944444444444444 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(2, 2) = 0.006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.01388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] + 0.01388888888888889 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.04166666666666667 * fft_matrix[(i - 2) + (j)*hei] - 0.08333333333333333 * fft_matrix[(i - 1) + (j)*hei] + 0.25 * fft_matrix[(i)+(j)*hei] - 0.08333333333333333 * fft_matrix[(i + 1) + (j)*hei] - 0.04166666666666667 * fft_matrix[(i + 2) + (j)*hei] + 0.01388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.02777777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.04166666666666667 * fft_matrix[(i)+(j - 2) * hei] - 0.08333333333333333 * fft_matrix[(i)+(j + 1) * hei] + 0.02777777777777778 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.01388888888888889 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.01388888888888889 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.04166666666666667 * fft_matrix[(i)+(j + 2) * hei] + 0.01388888888888889 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.01388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.01388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.02777777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.08333333333333333 * fft_matrix[(i)+(j - 1) * hei] + 0.02777777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(3, 2) = 0.01388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.01388888888888889 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.04166666666666667 * fft_matrix[(i - 2) + (j)*hei] - 0.08333333333333333 * fft_matrix[(i - 1) + (j)*hei] + 0.08333333333333333 * fft_matrix[(i + 1) + (j)*hei] - 0.04166666666666667 * fft_matrix[(i + 2) + (j)*hei] - 0.01388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.02777777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.02777777777777778 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.01388888888888889 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.01388888888888889 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.01388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.02777777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.02777777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(4, 2) = 0.003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.01388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.02083333333333333 * fft_matrix[(i - 2) + (j)*hei] + 0.08333333333333333 * fft_matrix[(i - 1) + (j)*hei] - 0.125 * fft_matrix[(i)+(j)*hei] + 0.08333333333333333 * fft_matrix[(i + 1) + (j)*hei] - 0.02083333333333333 * fft_matrix[(i + 2) + (j)*hei] + 0.006944444444444444 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.02777777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.02083333333333333 * fft_matrix[(i)+(j - 2) * hei] + 0.04166666666666667 * fft_matrix[(i)+(j + 1) * hei] - 0.02777777777777778 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.01388888888888889 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.02083333333333333 * fft_matrix[(i)+(j + 2) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.006944444444444444 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.02777777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.04166666666666667 * fft_matrix[(i)+(j - 1) * hei] - 0.02777777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(5, 2) = 0.003472222222222222 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.0006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.001388888888888889 * fft_matrix[(i + 3) + (j - 1) * hei] + 0.004166666666666667 * fft_matrix[(i - 2) + (j)*hei] - 0.02083333333333333 * fft_matrix[(i - 1) + (j)*hei] + 0.04166666666666667 * fft_matrix[(i)+(j)*hei] - 0.04166666666666667 * fft_matrix[(i + 1) + (j)*hei] + 0.02083333333333333 * fft_matrix[(i + 2) + (j)*hei] - 0.004166666666666667 * fft_matrix[(i + 3) + (j)*hei] - 0.001388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.006944444444444444 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.006944444444444444 * fft_matrix[(i)+(j - 2) * hei] - 0.01388888888888889 * fft_matrix[(i)+(j + 1) * hei] + 0.01388888888888889 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.001388888888888889 * fft_matrix[(i + 3) + (j + 1) * hei] - 0.0006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i)+(j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 3) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 3) + (j - 2) * hei] - 0.001388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.006944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.01388888888888889 * fft_matrix[(i)+(j - 1) * hei] + 0.01388888888888889 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(0, 3) = 0.001388888888888889 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.01805555555555556 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.0006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.001388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.03611111111111111 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.04583333333333333 * fft_matrix[(i)+(j - 2) * hei] - 0.09166666666666667 * fft_matrix[(i)+(j + 1) * hei] - 0.03611111111111111 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.001388888888888889 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.0006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.01805555555555556 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.04583333333333333 * fft_matrix[(i)+(j + 2) * hei] + 0.01805555555555556 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.01805555555555556 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.0006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.001388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.03611111111111111 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.09166666666666667 * fft_matrix[(i)+(j - 1) * hei] + 0.03611111111111111 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(1, 3) = 0.003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.03472222222222222 * fft_matrix[(i - 1) + (j - 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.006944444444444444 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.06944444444444444 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.06944444444444444 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.03472222222222222 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.03472222222222222 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.03472222222222222 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.06944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.06944444444444444 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(2, 3) = 0.01388888888888889 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.01388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.01388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.02777777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.04166666666666667 * fft_matrix[(i)+(j - 2) * hei] + 0.08333333333333333 * fft_matrix[(i)+(j + 1) * hei] - 0.02777777777777778 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.01388888888888889 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.01388888888888889 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.04166666666666667 * fft_matrix[(i)+(j + 2) * hei] + 0.01388888888888889 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.01388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.02777777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.08333333333333333 * fft_matrix[(i)+(j - 1) * hei] + 0.02777777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(3, 3) = 0.006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.01388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] + 0.01388888888888889 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.01388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.02777777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.02777777777777778 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.01388888888888889 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.01388888888888889 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.01388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.01388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.02777777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.02777777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(4, 3) = 0.01388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.02777777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.02083333333333333 * fft_matrix[(i)+(j - 2) * hei] - 0.04166666666666667 * fft_matrix[(i)+(j + 1) * hei] + 0.02777777777777778 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.01388888888888889 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.02083333333333333 * fft_matrix[(i)+(j + 2) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.01388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.006944444444444444 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.02777777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.04166666666666667 * fft_matrix[(i)+(j - 1) * hei] - 0.02777777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(5, 3) = 0.0006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.001388888888888889 * fft_matrix[(i + 3) + (j - 1) * hei] + 0.001388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.006944444444444444 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.006944444444444444 * fft_matrix[(i)+(j - 2) * hei] + 0.01388888888888889 * fft_matrix[(i)+(j + 1) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.001388888888888889 * fft_matrix[(i + 3) + (j + 1) * hei] - 0.0006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i)+(j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 3) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.0006944444444444444 * fft_matrix[(i + 3) + (j - 2) * hei] - 0.001388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.006944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.01388888888888889 * fft_matrix[(i)+(j - 1) * hei] + 0.01388888888888889 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(0, 4) = 0.0003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.009027777777777778 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.001388888888888889 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.002083333333333333 * fft_matrix[(i - 2) + (j)*hei] + 0.05416666666666667 * fft_matrix[(i - 1) + (j)*hei] + 0.1375 * fft_matrix[(i)+(j)*hei] + 0.05416666666666667 * fft_matrix[(i + 1) + (j)*hei] + 0.002083333333333333 * fft_matrix[(i + 2) + (j)*hei] - 0.001388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.03611111111111111 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.02291666666666667 * fft_matrix[(i)+(j - 2) * hei] - 0.09166666666666667 * fft_matrix[(i)+(j + 1) * hei] - 0.03611111111111111 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.001388888888888889 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.0003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.009027777777777778 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.02291666666666667 * fft_matrix[(i)+(j + 2) * hei] + 0.009027777777777778 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.0003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.009027777777777778 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.0003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.001388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.03611111111111111 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.09166666666666667 * fft_matrix[(i)+(j - 1) * hei] - 0.03611111111111111 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(1, 4) = 0.1041666666666667 * fft_matrix[(i + 1) + (j)*hei] - 0.01736111111111111 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.01041666666666667 * fft_matrix[(i - 2) + (j)*hei] - 0.1041666666666667 * fft_matrix[(i - 1) + (j)*hei] - 0.001736111111111111 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.01041666666666667 * fft_matrix[(i + 2) + (j)*hei] + 0.006944444444444444 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.06944444444444444 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.06944444444444444 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.001736111111111111 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.01736111111111111 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.01736111111111111 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.001736111111111111 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.01736111111111111 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.001736111111111111 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.006944444444444444 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.06944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.06944444444444444 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(2, 4) = 0.003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.006944444444444444 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.01388888888888889 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.02083333333333333 * fft_matrix[(i - 2) + (j)*hei] + 0.04166666666666667 * fft_matrix[(i - 1) + (j)*hei] - 0.125 * fft_matrix[(i)+(j)*hei] + 0.04166666666666667 * fft_matrix[(i + 1) + (j)*hei] + 0.02083333333333333 * fft_matrix[(i + 2) + (j)*hei] - 0.01388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.02777777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.02083333333333333 * fft_matrix[(i)+(j - 2) * hei] + 0.08333333333333333 * fft_matrix[(i)+(j + 1) * hei] - 0.02777777777777778 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.01388888888888889 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.02083333333333333 * fft_matrix[(i)+(j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.01388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.02777777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.08333333333333333 * fft_matrix[(i)+(j - 1) * hei] - 0.02777777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(3, 4) = 0.006944444444444444 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.01388888888888889 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.02083333333333333 * fft_matrix[(i - 2) + (j)*hei] + 0.04166666666666667 * fft_matrix[(i - 1) + (j)*hei] - 0.04166666666666667 * fft_matrix[(i + 1) + (j)*hei] + 0.02083333333333333 * fft_matrix[(i + 2) + (j)*hei] + 0.01388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.02777777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.02777777777777778 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.01388888888888889 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.01388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.02777777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.02777777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(4, 4) = 0.001736111111111111 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.01041666666666667 * fft_matrix[(i - 2) + (j)*hei] - 0.04166666666666667 * fft_matrix[(i - 1) + (j)*hei] + 0.0625 * fft_matrix[(i)+(j)*hei] - 0.04166666666666667 * fft_matrix[(i + 1) + (j)*hei] + 0.01041666666666667 * fft_matrix[(i + 2) + (j)*hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.02777777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.01041666666666667 * fft_matrix[(i)+(j - 2) * hei] - 0.04166666666666667 * fft_matrix[(i)+(j + 1) * hei] + 0.02777777777777778 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.001736111111111111 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.01041666666666667 * fft_matrix[(i)+(j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.001736111111111111 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.001736111111111111 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.02777777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.04166666666666667 * fft_matrix[(i)+(j - 1) * hei] + 0.02777777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(5, 4) = 0.001736111111111111 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.0003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.001388888888888889 * fft_matrix[(i + 3) + (j - 1) * hei] - 0.002083333333333333 * fft_matrix[(i - 2) + (j)*hei] + 0.01041666666666667 * fft_matrix[(i - 1) + (j)*hei] - 0.02083333333333333 * fft_matrix[(i)+(j)*hei] + 0.02083333333333333 * fft_matrix[(i + 1) + (j)*hei] - 0.01041666666666667 * fft_matrix[(i + 2) + (j)*hei] + 0.002083333333333333 * fft_matrix[(i + 3) + (j)*hei] + 0.001388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.006944444444444444 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.003472222222222222 * fft_matrix[(i)+(j - 2) * hei] + 0.01388888888888889 * fft_matrix[(i)+(j + 1) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.001388888888888889 * fft_matrix[(i + 3) + (j + 1) * hei] - 0.0003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.001736111111111111 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.003472222222222222 * fft_matrix[(i)+(j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 1) + (j + 2) * hei] - 0.001736111111111111 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.0003472222222222222 * fft_matrix[(i + 3) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.001736111111111111 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.0003472222222222222 * fft_matrix[(i + 3) + (j - 2) * hei] + 0.001388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.006944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.01388888888888889 * fft_matrix[(i)+(j - 1) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(0, 5) = 0.0003472222222222222 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.001805555555555556 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.00006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.0006944444444444444 * fft_matrix[(i - 2) + (j)*hei] - 0.01805555555555556 * fft_matrix[(i - 1) + (j)*hei] - 0.04583333333333333 * fft_matrix[(i)+(j)*hei] - 0.01805555555555556 * fft_matrix[(i + 1) + (j)*hei] - 0.0006944444444444444 * fft_matrix[(i + 2) + (j)*hei] + 0.0006944444444444444 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.01805555555555556 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.004583333333333333 * fft_matrix[(i)+(j - 2) * hei] + 0.04583333333333333 * fft_matrix[(i)+(j + 1) * hei] + 0.01805555555555556 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.0006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.0003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.009027777777777778 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.02291666666666667 * fft_matrix[(i)+(j + 2) * hei] - 0.009027777777777778 * fft_matrix[(i + 1) + (j + 2) * hei] - 0.0003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.001805555555555556 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.00006944444444444444 * fft_matrix[(i - 2) + (j + 3) * hei] + 0.001805555555555556 * fft_matrix[(i - 1) + (j + 3) * hei] + 0.004583333333333333 * fft_matrix[(i)+(j + 3) * hei] + 0.001805555555555556 * fft_matrix[(i + 1) + (j + 3) * hei] + 0.00006944444444444444 * fft_matrix[(i + 2) + (j + 3) * hei] - 0.00006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.0003472222222222222 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.009027777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.02291666666666667 * fft_matrix[(i)+(j - 1) * hei] + 0.009027777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(1, 5) = 0.0003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.003472222222222222 * fft_matrix[(i - 1) + (j - 2) * hei] + 0.001736111111111111 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.003472222222222222 * fft_matrix[(i - 2) + (j)*hei] + 0.03472222222222222 * fft_matrix[(i - 1) + (j)*hei] - 0.03472222222222222 * fft_matrix[(i + 1) + (j)*hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j)*hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.03472222222222222 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.03472222222222222 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.001736111111111111 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.01736111111111111 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.01736111111111111 * fft_matrix[(i + 1) + (j + 2) * hei] - 0.001736111111111111 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.0003472222222222222 * fft_matrix[(i - 2) + (j + 3) * hei] - 0.003472222222222222 * fft_matrix[(i - 1) + (j + 3) * hei] + 0.003472222222222222 * fft_matrix[(i + 1) + (j + 3) * hei] + 0.0003472222222222222 * fft_matrix[(i + 2) + (j + 3) * hei] - 0.0003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.001736111111111111 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.01736111111111111 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.01736111111111111 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(2, 5) = 0.003472222222222222 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.001388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.0006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j)*hei] - 0.01388888888888889 * fft_matrix[(i - 1) + (j)*hei] + 0.04166666666666667 * fft_matrix[(i)+(j)*hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j)*hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j)*hei] + 0.006944444444444444 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.01388888888888889 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.004166666666666667 * fft_matrix[(i)+(j - 2) * hei] - 0.04166666666666667 * fft_matrix[(i)+(j + 1) * hei] + 0.01388888888888889 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.02083333333333333 * fft_matrix[(i)+(j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.001388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.0006944444444444444 * fft_matrix[(i - 2) + (j + 3) * hei] + 0.001388888888888889 * fft_matrix[(i - 1) + (j + 3) * hei] - 0.004166666666666667 * fft_matrix[(i)+(j + 3) * hei] + 0.001388888888888889 * fft_matrix[(i + 1) + (j + 3) * hei] + 0.0006944444444444444 * fft_matrix[(i + 2) + (j + 3) * hei] - 0.0006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.003472222222222222 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.006944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.02083333333333333 * fft_matrix[(i)+(j - 1) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(3, 5) = 0.0006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.001388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.006944444444444444 * fft_matrix[(i - 2) + (j)*hei] - 0.01388888888888889 * fft_matrix[(i - 1) + (j)*hei] + 0.01388888888888889 * fft_matrix[(i + 1) + (j)*hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j)*hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.01388888888888889 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.001388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.0006944444444444444 * fft_matrix[(i - 2) + (j + 3) * hei] + 0.001388888888888889 * fft_matrix[(i - 1) + (j + 3) * hei] - 0.001388888888888889 * fft_matrix[(i + 1) + (j + 3) * hei] + 0.0006944444444444444 * fft_matrix[(i + 2) + (j + 3) * hei] - 0.0006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.006944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(4, 5) = 0.001388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.0003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.001736111111111111 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j)*hei] + 0.01388888888888889 * fft_matrix[(i - 1) + (j)*hei] - 0.02083333333333333 * fft_matrix[(i)+(j)*hei] + 0.01388888888888889 * fft_matrix[(i + 1) + (j)*hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j)*hei] + 0.003472222222222222 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.01388888888888889 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.002083333333333333 * fft_matrix[(i)+(j - 2) * hei] + 0.02083333333333333 * fft_matrix[(i)+(j + 1) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.001736111111111111 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.01041666666666667 * fft_matrix[(i)+(j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] - 0.001736111111111111 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.001388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.0003472222222222222 * fft_matrix[(i - 2) + (j + 3) * hei] - 0.001388888888888889 * fft_matrix[(i - 1) + (j + 3) * hei] + 0.002083333333333333 * fft_matrix[(i)+(j + 3) * hei] - 0.001388888888888889 * fft_matrix[(i + 1) + (j + 3) * hei] + 0.0003472222222222222 * fft_matrix[(i + 2) + (j + 3) * hei] - 0.0003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.001736111111111111 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.006944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.01041666666666667 * fft_matrix[(i)+(j - 1) * hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(5, 5) = 0.00006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.0003472222222222222 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.001736111111111111 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.0003472222222222222 * fft_matrix[(i + 3) + (j - 1) * hei] + 0.0006944444444444444 * fft_matrix[(i - 2) + (j)*hei] - 0.003472222222222222 * fft_matrix[(i - 1) + (j)*hei] + 0.006944444444444444 * fft_matrix[(i)+(j)*hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j)*hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j)*hei] - 0.0006944444444444444 * fft_matrix[(i + 3) + (j)*hei] - 0.0006944444444444444 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.003472222222222222 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.0006944444444444444 * fft_matrix[(i)+(j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i)+(j + 1) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.0006944444444444444 * fft_matrix[(i + 3) + (j + 1) * hei] + 0.0003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.001736111111111111 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i)+(j + 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.001736111111111111 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.0003472222222222222 * fft_matrix[(i + 3) + (j + 2) * hei] - 0.0006944444444444444 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.00006944444444444444 * fft_matrix[(i - 2) + (j + 3) * hei] + 0.0003472222222222222 * fft_matrix[(i - 1) + (j + 3) * hei] - 0.0006944444444444444 * fft_matrix[(i)+(j + 3) * hei] + 0.0006944444444444444 * fft_matrix[(i + 1) + (j + 3) * hei] - 0.0003472222222222222 * fft_matrix[(i + 2) + (j + 3) * hei] + 0.00006944444444444444 * fft_matrix[(i + 3) + (j + 3) * hei] + 0.0003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.00006944444444444444 * fft_matrix[(i + 3) + (j - 2) * hei] - 0.0003472222222222222 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.001736111111111111 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.003472222222222222 * fft_matrix[(i)+(j - 1) * hei] + 0.003472222222222222 * fft_matrix[(i + 1) + (j - 1) * hei];
	}
		break;
	default:
	{
		if ((j < 2) || (i < 2) || (j >= ((wid)-3)) || (i >= ((hei)-3)))
		{
			bic_var[tid_self].valid = false;
			for (int p = 0; p < 6; p++)
			{
				for (int q = 0; q < 6; q++)
				{
					bic_var[tid_self].InterpCoef_mat(p, q) = 0;
				}
			}
			return;
		}
		bic_var[tid_self].valid = true;
		bic_var[tid_self].InterpCoef_mat(0, 0) = 0.00006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.001805555555555556 * fft_matrix[(i - 1) + (j - 2) * hei] + 0.001805555555555556 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.004583333333333333 * fft_matrix[(i - 2) + (j)*hei] + 0.1191666666666667 * fft_matrix[(i - 1) + (j)*hei] + 0.3025 * fft_matrix[(i)+(j)*hei] + 0.1191666666666667 * fft_matrix[(i + 1) + (j)*hei] + 0.004583333333333333 * fft_matrix[(i + 2) + (j)*hei] + 0.001805555555555556 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.04694444444444444 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.004583333333333333 * fft_matrix[(i)+(j - 2) * hei] + 0.1191666666666667 * fft_matrix[(i)+(j + 1) * hei] + 0.04694444444444444 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.001805555555555556 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.00006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.001805555555555556 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.004583333333333333 * fft_matrix[(i)+(j + 2) * hei] + 0.001805555555555556 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.00006944444444444444 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.001805555555555556 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.00006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.001805555555555556 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.04694444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.1191666666666667 * fft_matrix[(i)+(j - 1) * hei] + 0.04694444444444444 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(1, 0) = 0.009027777777777778 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.003472222222222222 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.0003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.02291666666666667 * fft_matrix[(i - 2) + (j)*hei] - 0.2291666666666667 * fft_matrix[(i - 1) + (j)*hei] + 0.2291666666666667 * fft_matrix[(i + 1) + (j)*hei] + 0.02291666666666667 * fft_matrix[(i + 2) + (j)*hei] - 0.009027777777777778 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.09027777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.09027777777777778 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.009027777777777778 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.0003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.003472222222222222 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.0003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.0003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.009027777777777778 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.09027777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.09027777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(2, 0) = 0.0006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.001388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] + 0.01805555555555556 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.04583333333333333 * fft_matrix[(i - 2) + (j)*hei] + 0.09166666666666667 * fft_matrix[(i - 1) + (j)*hei] - 0.275 * fft_matrix[(i)+(j)*hei] + 0.09166666666666667 * fft_matrix[(i + 1) + (j)*hei] + 0.04583333333333333 * fft_matrix[(i + 2) + (j)*hei] + 0.01805555555555556 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.03611111111111111 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.004166666666666667 * fft_matrix[(i)+(j - 2) * hei] - 0.1083333333333333 * fft_matrix[(i)+(j + 1) * hei] + 0.03611111111111111 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.01805555555555556 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.0006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.001388888888888889 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.004166666666666667 * fft_matrix[(i)+(j + 2) * hei] + 0.001388888888888889 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.001388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.01805555555555556 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.03611111111111111 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.1083333333333333 * fft_matrix[(i)+(j - 1) * hei] + 0.03611111111111111 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(3, 0) = 0.001388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.0006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.01805555555555556 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.04583333333333333 * fft_matrix[(i - 2) + (j)*hei] + 0.09166666666666667 * fft_matrix[(i - 1) + (j)*hei] - 0.09166666666666667 * fft_matrix[(i + 1) + (j)*hei] + 0.04583333333333333 * fft_matrix[(i + 2) + (j)*hei] - 0.01805555555555556 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.03611111111111111 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.03611111111111111 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.01805555555555556 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.0006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.001388888888888889 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.001388888888888889 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.001388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.01805555555555556 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.03611111111111111 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.03611111111111111 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(4, 0) = 0.0003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.001388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] + 0.009027777777777778 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.02291666666666667 * fft_matrix[(i - 2) + (j)*hei] - 0.09166666666666667 * fft_matrix[(i - 1) + (j)*hei] + 0.1375 * fft_matrix[(i)+(j)*hei] - 0.09166666666666667 * fft_matrix[(i + 1) + (j)*hei] + 0.02291666666666667 * fft_matrix[(i + 2) + (j)*hei] + 0.009027777777777778 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.03611111111111111 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.002083333333333333 * fft_matrix[(i)+(j - 2) * hei] + 0.05416666666666667 * fft_matrix[(i)+(j + 1) * hei] - 0.03611111111111111 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.009027777777777778 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.0003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.001388888888888889 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.002083333333333333 * fft_matrix[(i)+(j + 2) * hei] - 0.001388888888888889 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.0003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.001388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.0003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.009027777777777778 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.03611111111111111 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.05416666666666667 * fft_matrix[(i)+(j - 1) * hei] - 0.03611111111111111 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(5, 0) = 0.0003472222222222222 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.00006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.009027777777777778 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.001805555555555556 * fft_matrix[(i + 3) + (j - 1) * hei] - 0.004583333333333333 * fft_matrix[(i - 2) + (j)*hei] + 0.02291666666666667 * fft_matrix[(i - 1) + (j)*hei] - 0.04583333333333333 * fft_matrix[(i)+(j)*hei] + 0.04583333333333333 * fft_matrix[(i + 1) + (j)*hei] - 0.02291666666666667 * fft_matrix[(i + 2) + (j)*hei] + 0.004583333333333333 * fft_matrix[(i + 3) + (j)*hei] - 0.001805555555555556 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.009027777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.0006944444444444444 * fft_matrix[(i)+(j - 2) * hei] - 0.01805555555555556 * fft_matrix[(i)+(j + 1) * hei] + 0.01805555555555556 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.009027777777777778 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.001805555555555556 * fft_matrix[(i + 3) + (j + 1) * hei] - 0.00006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.0003472222222222222 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.0006944444444444444 * fft_matrix[(i)+(j + 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] - 0.0003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.00006944444444444444 * fft_matrix[(i + 3) + (j + 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.0003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.00006944444444444444 * fft_matrix[(i + 3) + (j - 2) * hei] - 0.001805555555555556 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.009027777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.01805555555555556 * fft_matrix[(i)+(j - 1) * hei] + 0.01805555555555556 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(0, 1) = 0.003472222222222222 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.009027777777777778 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.0003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.09027777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.02291666666666667 * fft_matrix[(i)+(j - 2) * hei] + 0.2291666666666667 * fft_matrix[(i)+(j + 1) * hei] + 0.09027777777777778 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.0003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.009027777777777778 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.02291666666666667 * fft_matrix[(i)+(j + 2) * hei] + 0.009027777777777778 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.0003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.009027777777777778 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.0003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.09027777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.2291666666666667 * fft_matrix[(i)+(j - 1) * hei] - 0.09027777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(1, 1) = 0.001736111111111111 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.01736111111111111 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.01736111111111111 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.01736111111111111 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.1736111111111111 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.1736111111111111 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.01736111111111111 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.001736111111111111 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.01736111111111111 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.01736111111111111 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.001736111111111111 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.01736111111111111 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.001736111111111111 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.01736111111111111 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.1736111111111111 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.1736111111111111 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(2, 1) = 0.03472222222222222 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.006944444444444444 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.03472222222222222 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.06944444444444444 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.02083333333333333 * fft_matrix[(i)+(j - 2) * hei] - 0.2083333333333333 * fft_matrix[(i)+(j + 1) * hei] + 0.06944444444444444 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.03472222222222222 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.02083333333333333 * fft_matrix[(i)+(j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.03472222222222222 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.06944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.2083333333333333 * fft_matrix[(i)+(j - 1) * hei] - 0.06944444444444444 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(3, 1) = 0.003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.03472222222222222 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.03472222222222222 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.06944444444444444 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.06944444444444444 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.03472222222222222 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.03472222222222222 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.06944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.06944444444444444 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(4, 1) = 0.006944444444444444 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.001736111111111111 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.01736111111111111 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.01736111111111111 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.06944444444444444 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.01041666666666667 * fft_matrix[(i)+(j - 2) * hei] + 0.1041666666666667 * fft_matrix[(i)+(j + 1) * hei] - 0.06944444444444444 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.01736111111111111 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.001736111111111111 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.01041666666666667 * fft_matrix[(i)+(j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.001736111111111111 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.001736111111111111 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.01736111111111111 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.06944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.1041666666666667 * fft_matrix[(i)+(j - 1) * hei] + 0.06944444444444444 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(5, 1) = 0.0003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.001736111111111111 * fft_matrix[(i - 1) + (j - 2) * hei] + 0.01736111111111111 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.003472222222222222 * fft_matrix[(i + 3) + (j - 1) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.01736111111111111 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.003472222222222222 * fft_matrix[(i)+(j - 2) * hei] - 0.03472222222222222 * fft_matrix[(i)+(j + 1) * hei] + 0.03472222222222222 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.01736111111111111 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.003472222222222222 * fft_matrix[(i + 3) + (j + 1) * hei] - 0.0003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.001736111111111111 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.003472222222222222 * fft_matrix[(i)+(j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 1) + (j + 2) * hei] - 0.001736111111111111 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.0003472222222222222 * fft_matrix[(i + 3) + (j + 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.001736111111111111 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.0003472222222222222 * fft_matrix[(i + 3) + (j - 2) * hei] + 0.003472222222222222 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.01736111111111111 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.03472222222222222 * fft_matrix[(i)+(j - 1) * hei] - 0.03472222222222222 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(0, 2) = 0.0006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.01805555555555556 * fft_matrix[(i - 1) + (j - 2) * hei] + 0.001388888888888889 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.004166666666666667 * fft_matrix[(i - 2) + (j)*hei] - 0.1083333333333333 * fft_matrix[(i - 1) + (j)*hei] - 0.275 * fft_matrix[(i)+(j)*hei] - 0.1083333333333333 * fft_matrix[(i + 1) + (j)*hei] - 0.004166666666666667 * fft_matrix[(i + 2) + (j)*hei] + 0.001388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.03611111111111111 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.04583333333333333 * fft_matrix[(i)+(j - 2) * hei] + 0.09166666666666667 * fft_matrix[(i)+(j + 1) * hei] + 0.03611111111111111 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.001388888888888889 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.0006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.01805555555555556 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.04583333333333333 * fft_matrix[(i)+(j + 2) * hei] + 0.01805555555555556 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.01805555555555556 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.001388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.03611111111111111 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.09166666666666667 * fft_matrix[(i)+(j - 1) * hei] + 0.03611111111111111 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(1, 2) = 0.006944444444444444 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.03472222222222222 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.02083333333333333 * fft_matrix[(i - 2) + (j)*hei] + 0.2083333333333333 * fft_matrix[(i - 1) + (j)*hei] - 0.2083333333333333 * fft_matrix[(i + 1) + (j)*hei] - 0.02083333333333333 * fft_matrix[(i + 2) + (j)*hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.06944444444444444 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.06944444444444444 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.03472222222222222 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.03472222222222222 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.03472222222222222 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.06944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.06944444444444444 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(2, 2) = 0.006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.01388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] + 0.01388888888888889 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.04166666666666667 * fft_matrix[(i - 2) + (j)*hei] - 0.08333333333333333 * fft_matrix[(i - 1) + (j)*hei] + 0.25 * fft_matrix[(i)+(j)*hei] - 0.08333333333333333 * fft_matrix[(i + 1) + (j)*hei] - 0.04166666666666667 * fft_matrix[(i + 2) + (j)*hei] + 0.01388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.02777777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.04166666666666667 * fft_matrix[(i)+(j - 2) * hei] - 0.08333333333333333 * fft_matrix[(i)+(j + 1) * hei] + 0.02777777777777778 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.01388888888888889 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.01388888888888889 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.04166666666666667 * fft_matrix[(i)+(j + 2) * hei] + 0.01388888888888889 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.01388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.01388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.02777777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.08333333333333333 * fft_matrix[(i)+(j - 1) * hei] + 0.02777777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(3, 2) = 0.01388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.01388888888888889 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.04166666666666667 * fft_matrix[(i - 2) + (j)*hei] - 0.08333333333333333 * fft_matrix[(i - 1) + (j)*hei] + 0.08333333333333333 * fft_matrix[(i + 1) + (j)*hei] - 0.04166666666666667 * fft_matrix[(i + 2) + (j)*hei] - 0.01388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.02777777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.02777777777777778 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.01388888888888889 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.01388888888888889 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.01388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.02777777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.02777777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(4, 2) = 0.003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.01388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.02083333333333333 * fft_matrix[(i - 2) + (j)*hei] + 0.08333333333333333 * fft_matrix[(i - 1) + (j)*hei] - 0.125 * fft_matrix[(i)+(j)*hei] + 0.08333333333333333 * fft_matrix[(i + 1) + (j)*hei] - 0.02083333333333333 * fft_matrix[(i + 2) + (j)*hei] + 0.006944444444444444 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.02777777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.02083333333333333 * fft_matrix[(i)+(j - 2) * hei] + 0.04166666666666667 * fft_matrix[(i)+(j + 1) * hei] - 0.02777777777777778 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.01388888888888889 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.02083333333333333 * fft_matrix[(i)+(j + 2) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.006944444444444444 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.02777777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.04166666666666667 * fft_matrix[(i)+(j - 1) * hei] - 0.02777777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(5, 2) = 0.003472222222222222 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.0006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.001388888888888889 * fft_matrix[(i + 3) + (j - 1) * hei] + 0.004166666666666667 * fft_matrix[(i - 2) + (j)*hei] - 0.02083333333333333 * fft_matrix[(i - 1) + (j)*hei] + 0.04166666666666667 * fft_matrix[(i)+(j)*hei] - 0.04166666666666667 * fft_matrix[(i + 1) + (j)*hei] + 0.02083333333333333 * fft_matrix[(i + 2) + (j)*hei] - 0.004166666666666667 * fft_matrix[(i + 3) + (j)*hei] - 0.001388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.006944444444444444 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.006944444444444444 * fft_matrix[(i)+(j - 2) * hei] - 0.01388888888888889 * fft_matrix[(i)+(j + 1) * hei] + 0.01388888888888889 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.001388888888888889 * fft_matrix[(i + 3) + (j + 1) * hei] - 0.0006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i)+(j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 3) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 3) + (j - 2) * hei] - 0.001388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.006944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.01388888888888889 * fft_matrix[(i)+(j - 1) * hei] + 0.01388888888888889 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(0, 3) = 0.001388888888888889 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.01805555555555556 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.0006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.001388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.03611111111111111 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.04583333333333333 * fft_matrix[(i)+(j - 2) * hei] - 0.09166666666666667 * fft_matrix[(i)+(j + 1) * hei] - 0.03611111111111111 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.001388888888888889 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.0006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.01805555555555556 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.04583333333333333 * fft_matrix[(i)+(j + 2) * hei] + 0.01805555555555556 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.01805555555555556 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.0006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.001388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.03611111111111111 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.09166666666666667 * fft_matrix[(i)+(j - 1) * hei] + 0.03611111111111111 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(1, 3) = 0.003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.03472222222222222 * fft_matrix[(i - 1) + (j - 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.006944444444444444 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.06944444444444444 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.06944444444444444 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.03472222222222222 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.03472222222222222 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.03472222222222222 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.06944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.06944444444444444 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(2, 3) = 0.01388888888888889 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.01388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.01388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.02777777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.04166666666666667 * fft_matrix[(i)+(j - 2) * hei] + 0.08333333333333333 * fft_matrix[(i)+(j + 1) * hei] - 0.02777777777777778 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.01388888888888889 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.01388888888888889 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.04166666666666667 * fft_matrix[(i)+(j + 2) * hei] + 0.01388888888888889 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.01388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.02777777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.08333333333333333 * fft_matrix[(i)+(j - 1) * hei] + 0.02777777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(3, 3) = 0.006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.01388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] + 0.01388888888888889 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.01388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.02777777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.02777777777777778 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.01388888888888889 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.01388888888888889 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.01388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.01388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.02777777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.02777777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(4, 3) = 0.01388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.02777777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.02083333333333333 * fft_matrix[(i)+(j - 2) * hei] - 0.04166666666666667 * fft_matrix[(i)+(j + 1) * hei] + 0.02777777777777778 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.01388888888888889 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.02083333333333333 * fft_matrix[(i)+(j + 2) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.01388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.006944444444444444 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.02777777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.04166666666666667 * fft_matrix[(i)+(j - 1) * hei] - 0.02777777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(5, 3) = 0.0006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.001388888888888889 * fft_matrix[(i + 3) + (j - 1) * hei] + 0.001388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.006944444444444444 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.006944444444444444 * fft_matrix[(i)+(j - 2) * hei] + 0.01388888888888889 * fft_matrix[(i)+(j + 1) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.001388888888888889 * fft_matrix[(i + 3) + (j + 1) * hei] - 0.0006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i)+(j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 3) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.0006944444444444444 * fft_matrix[(i + 3) + (j - 2) * hei] - 0.001388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.006944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.01388888888888889 * fft_matrix[(i)+(j - 1) * hei] + 0.01388888888888889 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(0, 4) = 0.0003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.009027777777777778 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.001388888888888889 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.002083333333333333 * fft_matrix[(i - 2) + (j)*hei] + 0.05416666666666667 * fft_matrix[(i - 1) + (j)*hei] + 0.1375 * fft_matrix[(i)+(j)*hei] + 0.05416666666666667 * fft_matrix[(i + 1) + (j)*hei] + 0.002083333333333333 * fft_matrix[(i + 2) + (j)*hei] - 0.001388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.03611111111111111 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.02291666666666667 * fft_matrix[(i)+(j - 2) * hei] - 0.09166666666666667 * fft_matrix[(i)+(j + 1) * hei] - 0.03611111111111111 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.001388888888888889 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.0003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.009027777777777778 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.02291666666666667 * fft_matrix[(i)+(j + 2) * hei] + 0.009027777777777778 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.0003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.009027777777777778 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.0003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.001388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.03611111111111111 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.09166666666666667 * fft_matrix[(i)+(j - 1) * hei] - 0.03611111111111111 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(1, 4) = 0.1041666666666667 * fft_matrix[(i + 1) + (j)*hei] - 0.01736111111111111 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.01041666666666667 * fft_matrix[(i - 2) + (j)*hei] - 0.1041666666666667 * fft_matrix[(i - 1) + (j)*hei] - 0.001736111111111111 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.01041666666666667 * fft_matrix[(i + 2) + (j)*hei] + 0.006944444444444444 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.06944444444444444 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.06944444444444444 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.001736111111111111 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.01736111111111111 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.01736111111111111 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.001736111111111111 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.01736111111111111 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.001736111111111111 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.006944444444444444 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.06944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.06944444444444444 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(2, 4) = 0.003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.006944444444444444 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.01388888888888889 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.02083333333333333 * fft_matrix[(i - 2) + (j)*hei] + 0.04166666666666667 * fft_matrix[(i - 1) + (j)*hei] - 0.125 * fft_matrix[(i)+(j)*hei] + 0.04166666666666667 * fft_matrix[(i + 1) + (j)*hei] + 0.02083333333333333 * fft_matrix[(i + 2) + (j)*hei] - 0.01388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.02777777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.02083333333333333 * fft_matrix[(i)+(j - 2) * hei] + 0.08333333333333333 * fft_matrix[(i)+(j + 1) * hei] - 0.02777777777777778 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.01388888888888889 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.02083333333333333 * fft_matrix[(i)+(j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.01388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.02777777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.08333333333333333 * fft_matrix[(i)+(j - 1) * hei] - 0.02777777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(3, 4) = 0.006944444444444444 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.01388888888888889 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.02083333333333333 * fft_matrix[(i - 2) + (j)*hei] + 0.04166666666666667 * fft_matrix[(i - 1) + (j)*hei] - 0.04166666666666667 * fft_matrix[(i + 1) + (j)*hei] + 0.02083333333333333 * fft_matrix[(i + 2) + (j)*hei] + 0.01388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.02777777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.02777777777777778 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.01388888888888889 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.01388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.02777777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.02777777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(4, 4) = 0.001736111111111111 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.01041666666666667 * fft_matrix[(i - 2) + (j)*hei] - 0.04166666666666667 * fft_matrix[(i - 1) + (j)*hei] + 0.0625 * fft_matrix[(i)+(j)*hei] - 0.04166666666666667 * fft_matrix[(i + 1) + (j)*hei] + 0.01041666666666667 * fft_matrix[(i + 2) + (j)*hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.02777777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.01041666666666667 * fft_matrix[(i)+(j - 2) * hei] - 0.04166666666666667 * fft_matrix[(i)+(j + 1) * hei] + 0.02777777777777778 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.001736111111111111 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.01041666666666667 * fft_matrix[(i)+(j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.001736111111111111 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.001736111111111111 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.02777777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.04166666666666667 * fft_matrix[(i)+(j - 1) * hei] + 0.02777777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(5, 4) = 0.001736111111111111 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.0003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.001388888888888889 * fft_matrix[(i + 3) + (j - 1) * hei] - 0.002083333333333333 * fft_matrix[(i - 2) + (j)*hei] + 0.01041666666666667 * fft_matrix[(i - 1) + (j)*hei] - 0.02083333333333333 * fft_matrix[(i)+(j)*hei] + 0.02083333333333333 * fft_matrix[(i + 1) + (j)*hei] - 0.01041666666666667 * fft_matrix[(i + 2) + (j)*hei] + 0.002083333333333333 * fft_matrix[(i + 3) + (j)*hei] + 0.001388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.006944444444444444 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.003472222222222222 * fft_matrix[(i)+(j - 2) * hei] + 0.01388888888888889 * fft_matrix[(i)+(j + 1) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.001388888888888889 * fft_matrix[(i + 3) + (j + 1) * hei] - 0.0003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.001736111111111111 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.003472222222222222 * fft_matrix[(i)+(j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 1) + (j + 2) * hei] - 0.001736111111111111 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.0003472222222222222 * fft_matrix[(i + 3) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.001736111111111111 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.0003472222222222222 * fft_matrix[(i + 3) + (j - 2) * hei] + 0.001388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.006944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.01388888888888889 * fft_matrix[(i)+(j - 1) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(0, 5) = 0.0003472222222222222 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.001805555555555556 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.00006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.0006944444444444444 * fft_matrix[(i - 2) + (j)*hei] - 0.01805555555555556 * fft_matrix[(i - 1) + (j)*hei] - 0.04583333333333333 * fft_matrix[(i)+(j)*hei] - 0.01805555555555556 * fft_matrix[(i + 1) + (j)*hei] - 0.0006944444444444444 * fft_matrix[(i + 2) + (j)*hei] + 0.0006944444444444444 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.01805555555555556 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.004583333333333333 * fft_matrix[(i)+(j - 2) * hei] + 0.04583333333333333 * fft_matrix[(i)+(j + 1) * hei] + 0.01805555555555556 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.0006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.0003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.009027777777777778 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.02291666666666667 * fft_matrix[(i)+(j + 2) * hei] - 0.009027777777777778 * fft_matrix[(i + 1) + (j + 2) * hei] - 0.0003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.001805555555555556 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.00006944444444444444 * fft_matrix[(i - 2) + (j + 3) * hei] + 0.001805555555555556 * fft_matrix[(i - 1) + (j + 3) * hei] + 0.004583333333333333 * fft_matrix[(i)+(j + 3) * hei] + 0.001805555555555556 * fft_matrix[(i + 1) + (j + 3) * hei] + 0.00006944444444444444 * fft_matrix[(i + 2) + (j + 3) * hei] - 0.00006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.0003472222222222222 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.009027777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.02291666666666667 * fft_matrix[(i)+(j - 1) * hei] + 0.009027777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(1, 5) = 0.0003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.003472222222222222 * fft_matrix[(i - 1) + (j - 2) * hei] + 0.001736111111111111 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.003472222222222222 * fft_matrix[(i - 2) + (j)*hei] + 0.03472222222222222 * fft_matrix[(i - 1) + (j)*hei] - 0.03472222222222222 * fft_matrix[(i + 1) + (j)*hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j)*hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.03472222222222222 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.03472222222222222 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.001736111111111111 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.01736111111111111 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.01736111111111111 * fft_matrix[(i + 1) + (j + 2) * hei] - 0.001736111111111111 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.0003472222222222222 * fft_matrix[(i - 2) + (j + 3) * hei] - 0.003472222222222222 * fft_matrix[(i - 1) + (j + 3) * hei] + 0.003472222222222222 * fft_matrix[(i + 1) + (j + 3) * hei] + 0.0003472222222222222 * fft_matrix[(i + 2) + (j + 3) * hei] - 0.0003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.001736111111111111 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.01736111111111111 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.01736111111111111 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(2, 5) = 0.003472222222222222 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.001388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.0006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j)*hei] - 0.01388888888888889 * fft_matrix[(i - 1) + (j)*hei] + 0.04166666666666667 * fft_matrix[(i)+(j)*hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j)*hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j)*hei] + 0.006944444444444444 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.01388888888888889 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.004166666666666667 * fft_matrix[(i)+(j - 2) * hei] - 0.04166666666666667 * fft_matrix[(i)+(j + 1) * hei] + 0.01388888888888889 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.02083333333333333 * fft_matrix[(i)+(j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.001388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.0006944444444444444 * fft_matrix[(i - 2) + (j + 3) * hei] + 0.001388888888888889 * fft_matrix[(i - 1) + (j + 3) * hei] - 0.004166666666666667 * fft_matrix[(i)+(j + 3) * hei] + 0.001388888888888889 * fft_matrix[(i + 1) + (j + 3) * hei] + 0.0006944444444444444 * fft_matrix[(i + 2) + (j + 3) * hei] - 0.0006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.003472222222222222 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.006944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.02083333333333333 * fft_matrix[(i)+(j - 1) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(3, 5) = 0.0006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.001388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.006944444444444444 * fft_matrix[(i - 2) + (j)*hei] - 0.01388888888888889 * fft_matrix[(i - 1) + (j)*hei] + 0.01388888888888889 * fft_matrix[(i + 1) + (j)*hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j)*hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.01388888888888889 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.001388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.0006944444444444444 * fft_matrix[(i - 2) + (j + 3) * hei] + 0.001388888888888889 * fft_matrix[(i - 1) + (j + 3) * hei] - 0.001388888888888889 * fft_matrix[(i + 1) + (j + 3) * hei] + 0.0006944444444444444 * fft_matrix[(i + 2) + (j + 3) * hei] - 0.0006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.006944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(4, 5) = 0.001388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.0003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.001736111111111111 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j)*hei] + 0.01388888888888889 * fft_matrix[(i - 1) + (j)*hei] - 0.02083333333333333 * fft_matrix[(i)+(j)*hei] + 0.01388888888888889 * fft_matrix[(i + 1) + (j)*hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j)*hei] + 0.003472222222222222 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.01388888888888889 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.002083333333333333 * fft_matrix[(i)+(j - 2) * hei] + 0.02083333333333333 * fft_matrix[(i)+(j + 1) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.001736111111111111 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.01041666666666667 * fft_matrix[(i)+(j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] - 0.001736111111111111 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.001388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.0003472222222222222 * fft_matrix[(i - 2) + (j + 3) * hei] - 0.001388888888888889 * fft_matrix[(i - 1) + (j + 3) * hei] + 0.002083333333333333 * fft_matrix[(i)+(j + 3) * hei] - 0.001388888888888889 * fft_matrix[(i + 1) + (j + 3) * hei] + 0.0003472222222222222 * fft_matrix[(i + 2) + (j + 3) * hei] - 0.0003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.001736111111111111 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.006944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.01041666666666667 * fft_matrix[(i)+(j - 1) * hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j - 1) * hei];
		bic_var[tid_self].InterpCoef_mat(5, 5) = 0.00006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.0003472222222222222 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.001736111111111111 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.0003472222222222222 * fft_matrix[(i + 3) + (j - 1) * hei] + 0.0006944444444444444 * fft_matrix[(i - 2) + (j)*hei] - 0.003472222222222222 * fft_matrix[(i - 1) + (j)*hei] + 0.006944444444444444 * fft_matrix[(i)+(j)*hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j)*hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j)*hei] - 0.0006944444444444444 * fft_matrix[(i + 3) + (j)*hei] - 0.0006944444444444444 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.003472222222222222 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.0006944444444444444 * fft_matrix[(i)+(j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i)+(j + 1) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.0006944444444444444 * fft_matrix[(i + 3) + (j + 1) * hei] + 0.0003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.001736111111111111 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i)+(j + 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.001736111111111111 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.0003472222222222222 * fft_matrix[(i + 3) + (j + 2) * hei] - 0.0006944444444444444 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.00006944444444444444 * fft_matrix[(i - 2) + (j + 3) * hei] + 0.0003472222222222222 * fft_matrix[(i - 1) + (j + 3) * hei] - 0.0006944444444444444 * fft_matrix[(i)+(j + 3) * hei] + 0.0006944444444444444 * fft_matrix[(i + 1) + (j + 3) * hei] - 0.0003472222222222222 * fft_matrix[(i + 2) + (j + 3) * hei] + 0.00006944444444444444 * fft_matrix[(i + 3) + (j + 3) * hei] + 0.0003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.00006944444444444444 * fft_matrix[(i + 3) + (j - 2) * hei] - 0.0003472222222222222 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.001736111111111111 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.003472222222222222 * fft_matrix[(i)+(j - 1) * hei] + 0.003472222222222222 * fft_matrix[(i + 1) + (j - 1) * hei];
	}
		break;
	}
}

__global__ void Get_bicvar_float_Near(float* fft_matrix, InterpCoef_struct* bic_var, int wid, int hei)
{
	int tid = blockIdx.x * blockDim.x + threadIdx.x;
	int j = tid / (hei);
	int i = tid % (hei);

	if ((j < 0) || (i < 0) || (j >= ((wid))) || (i >= ((hei))))
	{
		return;
	}
	int tid_self = i * wid + j;
	if ((j < 1) || (i < 1) || (j >= ((wid)-1)) || (i >= ((hei)-1)))
	{
		bic_var[tid_self].valid = false;
		for (int p = 0; p < 6; p++)
		{
			for (int q = 0; q < 6; q++)
			{
				bic_var[tid_self].InterpCoef_mat(p, q) = 0;
			}
		}
		return;
	}
	bic_var[tid_self].valid = true;
	bic_var[tid_self].InterpCoef_mat(1, 0) = 1.0 * fft_matrix[i + 1 + j * hei] - 1.0 * fft_matrix[i + j * hei];
	bic_var[tid_self].InterpCoef_mat(0, 1) = 1.0 * fft_matrix[i + (j + 1) * hei] - 1.0 * fft_matrix[i + j * hei];
}
__global__ void Get_bicvar_float_Linear(float* fft_matrix, InterpCoef_struct* bic_var, int wid, int hei)
{
	int tid = blockIdx.x * blockDim.x + threadIdx.x;
	int j = tid / (hei);
	int i = tid % (hei);

	if ((j < 0) || (i < 0) || (j >= ((wid))) || (i >= ((hei))))
	{
		return;
	}
	int tid_self = i * wid + j;
	if ((j < 1) || (i < 1) || (j >= ((wid)-1)) || (i >= ((hei)-1)))
	{
		bic_var[tid_self].valid = false;
		for (int p = 0; p < 6; p++)
		{
			for (int q = 0; q < 6; q++)
			{
				bic_var[tid_self].InterpCoef_mat(p, q) = 0;
			}
		}
		return;
	}
	bic_var[tid_self].valid = true;
	bic_var[tid_self].InterpCoef_mat(0, 0) = 1.0 * fft_matrix[i + j * hei];
	bic_var[tid_self].InterpCoef_mat(1, 0) = 1.0 * fft_matrix[i + 1 + j * hei] - 1.0 * fft_matrix[i + j * hei];
	bic_var[tid_self].InterpCoef_mat(0, 1) = 1.0 * fft_matrix[i + (j + 1) * hei] - 1.0 * fft_matrix[i + j * hei];
	bic_var[tid_self].InterpCoef_mat(1, 1) = 1.0 * fft_matrix[i + 1 + (j + 1) * hei] - 1.0 * fft_matrix[i + 1 + j * hei]
		- 1.0 * fft_matrix[i + (j + 1) * hei] + 1.0 * fft_matrix[i + j * hei];
}
__global__ void Get_bicvar_float_Cubic(float* fft_matrix, InterpCoef_struct* bic_var, int wid, int hei)
{
	int tid = blockIdx.x * blockDim.x + threadIdx.x;
	int j = tid / (hei);
	int i = tid % (hei);

	if ((j < 0) || (i < 0) || (j >= ((wid))) || (i >= ((hei))))
	{
		return;
	}
	int tid_self = i * wid + j;

	if ((j < 1) || (i < 1) || (j >= ((wid)-2)) || (i >= ((hei)-2)))
	{
		bic_var[tid_self].valid = false;
		for (int p = 0; p < 6; p++)
		{
			for (int q = 0; q < 6; q++)
			{
				bic_var[tid_self].InterpCoef_mat(p, q) = 0;
			}
		}
		return;
	}
	bic_var[tid_self].valid = true;
	bic_var[tid_self].InterpCoef_mat(0, 0) = 1.0 * fft_matrix[(i)+(j)*hei];
	bic_var[tid_self].InterpCoef_mat(1, 0) = 0.5 * fft_matrix[(i + 1) + (j)*hei] - 0.5 * fft_matrix[(i - 1) + (j)*hei];
	bic_var[tid_self].InterpCoef_mat(2, 0) = 1.0 * fft_matrix[(i - 1) + (j)*hei] - 2.5 * fft_matrix[(i)+(j)*hei] + 2.0 * fft_matrix[(i + 1) + (j)*hei] - 0.5 * fft_matrix[(i + 2) + (j)*hei];
	bic_var[tid_self].InterpCoef_mat(3, 0) = 1.5 * fft_matrix[(i)+(j)*hei] - 0.5 * fft_matrix[(i - 1) + (j)*hei] - 1.5 * fft_matrix[(i + 1) + (j)*hei] + 0.5 * fft_matrix[(i + 2) + (j)*hei];
	bic_var[tid_self].InterpCoef_mat(0, 1) = 0.5 * fft_matrix[(i)+(j + 1) * hei] - 0.5 * fft_matrix[(i)+(j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(1, 1) = 0.25 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.25 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.25 * fft_matrix[(i + 1) + (j - 1) * hei] + 0.25 * fft_matrix[(i + 1) + (j + 1) * hei];
	bic_var[tid_self].InterpCoef_mat(2, 1) = 0.5 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.5 * fft_matrix[(i - 1) + (j - 1) * hei] + 1.25 * fft_matrix[(i)+(j - 1) * hei] - 1.25 * fft_matrix[(i)+(j + 1) * hei] - 1.0 * fft_matrix[(i + 1) + (j - 1) * hei] + 1.0 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.25 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.25 * fft_matrix[(i + 2) + (j + 1) * hei];
	bic_var[tid_self].InterpCoef_mat(3, 1) = 0.25 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.25 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.75 * fft_matrix[(i)+(j - 1) * hei] + 0.75 * fft_matrix[(i)+(j + 1) * hei] + 0.75 * fft_matrix[(i + 1) + (j - 1) * hei] - 0.75 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.25 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.25 * fft_matrix[(i + 2) + (j + 1) * hei];
	bic_var[tid_self].InterpCoef_mat(0, 2) = 1.0 * fft_matrix[(i)+(j - 1) * hei] - 2.5 * fft_matrix[(i)+(j)*hei] + 2.0 * fft_matrix[(i)+(j + 1) * hei] - 0.5 * fft_matrix[(i)+(j + 2) * hei];
	bic_var[tid_self].InterpCoef_mat(1, 2) = 1.25 * fft_matrix[(i - 1) + (j)*hei] - 0.5 * fft_matrix[(i - 1) + (j - 1) * hei] - 1.0 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.25 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.5 * fft_matrix[(i + 1) + (j - 1) * hei] - 1.25 * fft_matrix[(i + 1) + (j)*hei] + 1.0 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.25 * fft_matrix[(i + 1) + (j + 2) * hei];
	bic_var[tid_self].InterpCoef_mat(2, 2) = 1.0 * fft_matrix[(i - 1) + (j - 1) * hei] - 2.5 * fft_matrix[(i - 1) + (j)*hei] + 2.0 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.5 * fft_matrix[(i - 1) + (j + 2) * hei] - 2.5 * fft_matrix[(i)+(j - 1) * hei] + 6.25 * fft_matrix[(i)+(j)*hei] - 5.0 * fft_matrix[(i)+(j + 1) * hei] + 1.25 * fft_matrix[(i)+(j + 2) * hei] + 2.0 * fft_matrix[(i + 1) + (j - 1) * hei] - 5.0 * fft_matrix[(i + 1) + (j)*hei] + 4.0 * fft_matrix[(i + 1) + (j + 1) * hei] - 1.0 * fft_matrix[(i + 1) + (j + 2) * hei] - 0.5 * fft_matrix[(i + 2) + (j - 1) * hei] + 1.25 * fft_matrix[(i + 2) + (j)*hei] - 1.0 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.25 * fft_matrix[(i + 2) + (j + 2) * hei];
	bic_var[tid_self].InterpCoef_mat(3, 2) = 1.25 * fft_matrix[(i - 1) + (j)*hei] - 0.5 * fft_matrix[(i - 1) + (j - 1) * hei] - 1.0 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.25 * fft_matrix[(i - 1) + (j + 2) * hei] + 1.5 * fft_matrix[(i)+(j - 1) * hei] - 3.75 * fft_matrix[(i)+(j)*hei] + 3.0 * fft_matrix[(i)+(j + 1) * hei] - 0.75 * fft_matrix[(i)+(j + 2) * hei] - 1.5 * fft_matrix[(i + 1) + (j - 1) * hei] + 3.75 * fft_matrix[(i + 1) + (j)*hei] - 3.0 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.75 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.5 * fft_matrix[(i + 2) + (j - 1) * hei] - 1.25 * fft_matrix[(i + 2) + (j)*hei] + 1.0 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.25 * fft_matrix[(i + 2) + (j + 2) * hei];
	bic_var[tid_self].InterpCoef_mat(0, 3) = 1.5 * fft_matrix[(i)+(j)*hei] - 0.5 * fft_matrix[(i)+(j - 1) * hei] - 1.5 * fft_matrix[(i)+(j + 1) * hei] + 0.5 * fft_matrix[(i)+(j + 2) * hei];
	bic_var[tid_self].InterpCoef_mat(1, 3) = 0.25 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.75 * fft_matrix[(i - 1) + (j)*hei] + 0.75 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.25 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.25 * fft_matrix[(i + 1) + (j - 1) * hei] + 0.75 * fft_matrix[(i + 1) + (j)*hei] - 0.75 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.25 * fft_matrix[(i + 1) + (j + 2) * hei];
	bic_var[tid_self].InterpCoef_mat(2, 3) = 1.5 * fft_matrix[(i - 1) + (j)*hei] - 0.5 * fft_matrix[(i - 1) + (j - 1) * hei] - 1.5 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.5 * fft_matrix[(i - 1) + (j + 2) * hei] + 1.25 * fft_matrix[(i)+(j - 1) * hei] - 3.75 * fft_matrix[(i)+(j)*hei] + 3.75 * fft_matrix[(i)+(j + 1) * hei] - 1.25 * fft_matrix[(i)+(j + 2) * hei] - 1.0 * fft_matrix[(i + 1) + (j - 1) * hei] + 3.0 * fft_matrix[(i + 1) + (j)*hei] - 3.0 * fft_matrix[(i + 1) + (j + 1) * hei] + 1.0 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.25 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.75 * fft_matrix[(i + 2) + (j)*hei] + 0.75 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.25 * fft_matrix[(i + 2) + (j + 2) * hei];
	bic_var[tid_self].InterpCoef_mat(3, 3) = 0.25 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.75 * fft_matrix[(i - 1) + (j)*hei] + 0.75 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.25 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.75 * fft_matrix[(i)+(j - 1) * hei] + 2.25 * fft_matrix[(i)+(j)*hei] - 2.25 * fft_matrix[(i)+(j + 1) * hei] + 0.75 * fft_matrix[(i)+(j + 2) * hei] + 0.75 * fft_matrix[(i + 1) + (j - 1) * hei] - 2.25 * fft_matrix[(i + 1) + (j)*hei] + 2.25 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.75 * fft_matrix[(i + 1) + (j + 2) * hei] - 0.25 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.75 * fft_matrix[(i + 2) + (j)*hei] - 0.75 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.25 * fft_matrix[(i + 2) + (j + 2) * hei];
}
__global__ void Get_bicvar_float_Quintic(float* fft_matrix, InterpCoef_struct* bic_var, int wid, int hei)
{
	int tid = blockIdx.x * blockDim.x + threadIdx.x;
	int j = tid / (hei);
	int i = tid % (hei);

	if ((j < 0) || (i < 0) || (j >= ((wid))) || (i >= ((hei))))
	{
		return;
	}
	int tid_self = i * wid + j;
	if ((j < 2) || (i < 2) || (j >= ((wid)-3)) || (i >= ((hei)-3)))
	{
		bic_var[tid_self].valid = false;
		for (int p = 0; p < 6; p++)
		{
			for (int q = 0; q < 6; q++)
			{
				bic_var[tid_self].InterpCoef_mat(p, q) = 0;
			}
		}
		return;
	}
	bic_var[tid_self].valid = true;
	bic_var[tid_self].InterpCoef_mat(0, 0) = 0.00006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.001805555555555556 * fft_matrix[(i - 1) + (j - 2) * hei] + 0.001805555555555556 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.004583333333333333 * fft_matrix[(i - 2) + (j)*hei] + 0.1191666666666667 * fft_matrix[(i - 1) + (j)*hei] + 0.3025 * fft_matrix[(i)+(j)*hei] + 0.1191666666666667 * fft_matrix[(i + 1) + (j)*hei] + 0.004583333333333333 * fft_matrix[(i + 2) + (j)*hei] + 0.001805555555555556 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.04694444444444444 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.004583333333333333 * fft_matrix[(i)+(j - 2) * hei] + 0.1191666666666667 * fft_matrix[(i)+(j + 1) * hei] + 0.04694444444444444 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.001805555555555556 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.00006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.001805555555555556 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.004583333333333333 * fft_matrix[(i)+(j + 2) * hei] + 0.001805555555555556 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.00006944444444444444 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.001805555555555556 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.00006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.001805555555555556 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.04694444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.1191666666666667 * fft_matrix[(i)+(j - 1) * hei] + 0.04694444444444444 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(1, 0) = 0.009027777777777778 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.003472222222222222 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.0003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.02291666666666667 * fft_matrix[(i - 2) + (j)*hei] - 0.2291666666666667 * fft_matrix[(i - 1) + (j)*hei] + 0.2291666666666667 * fft_matrix[(i + 1) + (j)*hei] + 0.02291666666666667 * fft_matrix[(i + 2) + (j)*hei] - 0.009027777777777778 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.09027777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.09027777777777778 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.009027777777777778 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.0003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.003472222222222222 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.0003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.0003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.009027777777777778 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.09027777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.09027777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(2, 0) = 0.0006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.001388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] + 0.01805555555555556 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.04583333333333333 * fft_matrix[(i - 2) + (j)*hei] + 0.09166666666666667 * fft_matrix[(i - 1) + (j)*hei] - 0.275 * fft_matrix[(i)+(j)*hei] + 0.09166666666666667 * fft_matrix[(i + 1) + (j)*hei] + 0.04583333333333333 * fft_matrix[(i + 2) + (j)*hei] + 0.01805555555555556 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.03611111111111111 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.004166666666666667 * fft_matrix[(i)+(j - 2) * hei] - 0.1083333333333333 * fft_matrix[(i)+(j + 1) * hei] + 0.03611111111111111 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.01805555555555556 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.0006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.001388888888888889 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.004166666666666667 * fft_matrix[(i)+(j + 2) * hei] + 0.001388888888888889 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.001388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.01805555555555556 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.03611111111111111 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.1083333333333333 * fft_matrix[(i)+(j - 1) * hei] + 0.03611111111111111 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(3, 0) = 0.001388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.0006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.01805555555555556 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.04583333333333333 * fft_matrix[(i - 2) + (j)*hei] + 0.09166666666666667 * fft_matrix[(i - 1) + (j)*hei] - 0.09166666666666667 * fft_matrix[(i + 1) + (j)*hei] + 0.04583333333333333 * fft_matrix[(i + 2) + (j)*hei] - 0.01805555555555556 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.03611111111111111 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.03611111111111111 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.01805555555555556 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.0006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.001388888888888889 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.001388888888888889 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.001388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.01805555555555556 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.03611111111111111 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.03611111111111111 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(4, 0) = 0.0003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.001388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] + 0.009027777777777778 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.02291666666666667 * fft_matrix[(i - 2) + (j)*hei] - 0.09166666666666667 * fft_matrix[(i - 1) + (j)*hei] + 0.1375 * fft_matrix[(i)+(j)*hei] - 0.09166666666666667 * fft_matrix[(i + 1) + (j)*hei] + 0.02291666666666667 * fft_matrix[(i + 2) + (j)*hei] + 0.009027777777777778 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.03611111111111111 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.002083333333333333 * fft_matrix[(i)+(j - 2) * hei] + 0.05416666666666667 * fft_matrix[(i)+(j + 1) * hei] - 0.03611111111111111 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.009027777777777778 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.0003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.001388888888888889 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.002083333333333333 * fft_matrix[(i)+(j + 2) * hei] - 0.001388888888888889 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.0003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.001388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.0003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.009027777777777778 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.03611111111111111 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.05416666666666667 * fft_matrix[(i)+(j - 1) * hei] - 0.03611111111111111 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(5, 0) = 0.0003472222222222222 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.00006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.009027777777777778 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.001805555555555556 * fft_matrix[(i + 3) + (j - 1) * hei] - 0.004583333333333333 * fft_matrix[(i - 2) + (j)*hei] + 0.02291666666666667 * fft_matrix[(i - 1) + (j)*hei] - 0.04583333333333333 * fft_matrix[(i)+(j)*hei] + 0.04583333333333333 * fft_matrix[(i + 1) + (j)*hei] - 0.02291666666666667 * fft_matrix[(i + 2) + (j)*hei] + 0.004583333333333333 * fft_matrix[(i + 3) + (j)*hei] - 0.001805555555555556 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.009027777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.0006944444444444444 * fft_matrix[(i)+(j - 2) * hei] - 0.01805555555555556 * fft_matrix[(i)+(j + 1) * hei] + 0.01805555555555556 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.009027777777777778 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.001805555555555556 * fft_matrix[(i + 3) + (j + 1) * hei] - 0.00006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.0003472222222222222 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.0006944444444444444 * fft_matrix[(i)+(j + 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] - 0.0003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.00006944444444444444 * fft_matrix[(i + 3) + (j + 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.0003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.00006944444444444444 * fft_matrix[(i + 3) + (j - 2) * hei] - 0.001805555555555556 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.009027777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.01805555555555556 * fft_matrix[(i)+(j - 1) * hei] + 0.01805555555555556 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(0, 1) = 0.003472222222222222 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.009027777777777778 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.0003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.09027777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.02291666666666667 * fft_matrix[(i)+(j - 2) * hei] + 0.2291666666666667 * fft_matrix[(i)+(j + 1) * hei] + 0.09027777777777778 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.0003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.009027777777777778 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.02291666666666667 * fft_matrix[(i)+(j + 2) * hei] + 0.009027777777777778 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.0003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.009027777777777778 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.0003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.09027777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.2291666666666667 * fft_matrix[(i)+(j - 1) * hei] - 0.09027777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(1, 1) = 0.001736111111111111 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.01736111111111111 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.01736111111111111 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.01736111111111111 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.1736111111111111 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.1736111111111111 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.01736111111111111 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.001736111111111111 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.01736111111111111 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.01736111111111111 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.001736111111111111 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.01736111111111111 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.001736111111111111 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.01736111111111111 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.1736111111111111 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.1736111111111111 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(2, 1) = 0.03472222222222222 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.006944444444444444 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.03472222222222222 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.06944444444444444 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.02083333333333333 * fft_matrix[(i)+(j - 2) * hei] - 0.2083333333333333 * fft_matrix[(i)+(j + 1) * hei] + 0.06944444444444444 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.03472222222222222 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.02083333333333333 * fft_matrix[(i)+(j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.03472222222222222 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.06944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.2083333333333333 * fft_matrix[(i)+(j - 1) * hei] - 0.06944444444444444 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(3, 1) = 0.003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.03472222222222222 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.03472222222222222 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.06944444444444444 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.06944444444444444 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.03472222222222222 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.03472222222222222 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.06944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.06944444444444444 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(4, 1) = 0.006944444444444444 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.001736111111111111 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.01736111111111111 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.01736111111111111 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.06944444444444444 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.01041666666666667 * fft_matrix[(i)+(j - 2) * hei] + 0.1041666666666667 * fft_matrix[(i)+(j + 1) * hei] - 0.06944444444444444 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.01736111111111111 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.001736111111111111 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.01041666666666667 * fft_matrix[(i)+(j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.001736111111111111 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.001736111111111111 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.01736111111111111 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.06944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.1041666666666667 * fft_matrix[(i)+(j - 1) * hei] + 0.06944444444444444 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(5, 1) = 0.0003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.001736111111111111 * fft_matrix[(i - 1) + (j - 2) * hei] + 0.01736111111111111 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.003472222222222222 * fft_matrix[(i + 3) + (j - 1) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.01736111111111111 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.003472222222222222 * fft_matrix[(i)+(j - 2) * hei] - 0.03472222222222222 * fft_matrix[(i)+(j + 1) * hei] + 0.03472222222222222 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.01736111111111111 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.003472222222222222 * fft_matrix[(i + 3) + (j + 1) * hei] - 0.0003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.001736111111111111 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.003472222222222222 * fft_matrix[(i)+(j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 1) + (j + 2) * hei] - 0.001736111111111111 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.0003472222222222222 * fft_matrix[(i + 3) + (j + 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.001736111111111111 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.0003472222222222222 * fft_matrix[(i + 3) + (j - 2) * hei] + 0.003472222222222222 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.01736111111111111 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.03472222222222222 * fft_matrix[(i)+(j - 1) * hei] - 0.03472222222222222 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(0, 2) = 0.0006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.01805555555555556 * fft_matrix[(i - 1) + (j - 2) * hei] + 0.001388888888888889 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.004166666666666667 * fft_matrix[(i - 2) + (j)*hei] - 0.1083333333333333 * fft_matrix[(i - 1) + (j)*hei] - 0.275 * fft_matrix[(i)+(j)*hei] - 0.1083333333333333 * fft_matrix[(i + 1) + (j)*hei] - 0.004166666666666667 * fft_matrix[(i + 2) + (j)*hei] + 0.001388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.03611111111111111 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.04583333333333333 * fft_matrix[(i)+(j - 2) * hei] + 0.09166666666666667 * fft_matrix[(i)+(j + 1) * hei] + 0.03611111111111111 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.001388888888888889 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.0006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.01805555555555556 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.04583333333333333 * fft_matrix[(i)+(j + 2) * hei] + 0.01805555555555556 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.01805555555555556 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.001388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.03611111111111111 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.09166666666666667 * fft_matrix[(i)+(j - 1) * hei] + 0.03611111111111111 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(1, 2) = 0.006944444444444444 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.03472222222222222 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.02083333333333333 * fft_matrix[(i - 2) + (j)*hei] + 0.2083333333333333 * fft_matrix[(i - 1) + (j)*hei] - 0.2083333333333333 * fft_matrix[(i + 1) + (j)*hei] - 0.02083333333333333 * fft_matrix[(i + 2) + (j)*hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.06944444444444444 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.06944444444444444 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.03472222222222222 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.03472222222222222 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.03472222222222222 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.06944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.06944444444444444 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(2, 2) = 0.006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.01388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] + 0.01388888888888889 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.04166666666666667 * fft_matrix[(i - 2) + (j)*hei] - 0.08333333333333333 * fft_matrix[(i - 1) + (j)*hei] + 0.25 * fft_matrix[(i)+(j)*hei] - 0.08333333333333333 * fft_matrix[(i + 1) + (j)*hei] - 0.04166666666666667 * fft_matrix[(i + 2) + (j)*hei] + 0.01388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.02777777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.04166666666666667 * fft_matrix[(i)+(j - 2) * hei] - 0.08333333333333333 * fft_matrix[(i)+(j + 1) * hei] + 0.02777777777777778 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.01388888888888889 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.01388888888888889 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.04166666666666667 * fft_matrix[(i)+(j + 2) * hei] + 0.01388888888888889 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.01388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.01388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.02777777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.08333333333333333 * fft_matrix[(i)+(j - 1) * hei] + 0.02777777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(3, 2) = 0.01388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.01388888888888889 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.04166666666666667 * fft_matrix[(i - 2) + (j)*hei] - 0.08333333333333333 * fft_matrix[(i - 1) + (j)*hei] + 0.08333333333333333 * fft_matrix[(i + 1) + (j)*hei] - 0.04166666666666667 * fft_matrix[(i + 2) + (j)*hei] - 0.01388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.02777777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.02777777777777778 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.01388888888888889 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.01388888888888889 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.01388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.02777777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.02777777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(4, 2) = 0.003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.01388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.02083333333333333 * fft_matrix[(i - 2) + (j)*hei] + 0.08333333333333333 * fft_matrix[(i - 1) + (j)*hei] - 0.125 * fft_matrix[(i)+(j)*hei] + 0.08333333333333333 * fft_matrix[(i + 1) + (j)*hei] - 0.02083333333333333 * fft_matrix[(i + 2) + (j)*hei] + 0.006944444444444444 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.02777777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.02083333333333333 * fft_matrix[(i)+(j - 2) * hei] + 0.04166666666666667 * fft_matrix[(i)+(j + 1) * hei] - 0.02777777777777778 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.01388888888888889 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.02083333333333333 * fft_matrix[(i)+(j + 2) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.006944444444444444 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.02777777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.04166666666666667 * fft_matrix[(i)+(j - 1) * hei] - 0.02777777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(5, 2) = 0.003472222222222222 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.0006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.001388888888888889 * fft_matrix[(i + 3) + (j - 1) * hei] + 0.004166666666666667 * fft_matrix[(i - 2) + (j)*hei] - 0.02083333333333333 * fft_matrix[(i - 1) + (j)*hei] + 0.04166666666666667 * fft_matrix[(i)+(j)*hei] - 0.04166666666666667 * fft_matrix[(i + 1) + (j)*hei] + 0.02083333333333333 * fft_matrix[(i + 2) + (j)*hei] - 0.004166666666666667 * fft_matrix[(i + 3) + (j)*hei] - 0.001388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.006944444444444444 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.006944444444444444 * fft_matrix[(i)+(j - 2) * hei] - 0.01388888888888889 * fft_matrix[(i)+(j + 1) * hei] + 0.01388888888888889 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.001388888888888889 * fft_matrix[(i + 3) + (j + 1) * hei] - 0.0006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i)+(j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 3) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 3) + (j - 2) * hei] - 0.001388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.006944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.01388888888888889 * fft_matrix[(i)+(j - 1) * hei] + 0.01388888888888889 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(0, 3) = 0.001388888888888889 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.01805555555555556 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.0006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.001388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.03611111111111111 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.04583333333333333 * fft_matrix[(i)+(j - 2) * hei] - 0.09166666666666667 * fft_matrix[(i)+(j + 1) * hei] - 0.03611111111111111 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.001388888888888889 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.0006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.01805555555555556 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.04583333333333333 * fft_matrix[(i)+(j + 2) * hei] + 0.01805555555555556 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.01805555555555556 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.0006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.001388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.03611111111111111 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.09166666666666667 * fft_matrix[(i)+(j - 1) * hei] + 0.03611111111111111 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(1, 3) = 0.003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.03472222222222222 * fft_matrix[(i - 1) + (j - 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.006944444444444444 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.06944444444444444 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.06944444444444444 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.03472222222222222 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.03472222222222222 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.03472222222222222 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.06944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.06944444444444444 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(2, 3) = 0.01388888888888889 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.01388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.01388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.02777777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.04166666666666667 * fft_matrix[(i)+(j - 2) * hei] + 0.08333333333333333 * fft_matrix[(i)+(j + 1) * hei] - 0.02777777777777778 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.01388888888888889 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.01388888888888889 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.04166666666666667 * fft_matrix[(i)+(j + 2) * hei] + 0.01388888888888889 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.01388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.02777777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.08333333333333333 * fft_matrix[(i)+(j - 1) * hei] + 0.02777777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(3, 3) = 0.006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.01388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] + 0.01388888888888889 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.01388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.02777777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.02777777777777778 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.01388888888888889 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.01388888888888889 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.01388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.01388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.02777777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.02777777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(4, 3) = 0.01388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.02777777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.02083333333333333 * fft_matrix[(i)+(j - 2) * hei] - 0.04166666666666667 * fft_matrix[(i)+(j + 1) * hei] + 0.02777777777777778 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.01388888888888889 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.02083333333333333 * fft_matrix[(i)+(j + 2) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.01388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.006944444444444444 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.02777777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.04166666666666667 * fft_matrix[(i)+(j - 1) * hei] - 0.02777777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(5, 3) = 0.0006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.001388888888888889 * fft_matrix[(i + 3) + (j - 1) * hei] + 0.001388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.006944444444444444 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.006944444444444444 * fft_matrix[(i)+(j - 2) * hei] + 0.01388888888888889 * fft_matrix[(i)+(j + 1) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.001388888888888889 * fft_matrix[(i + 3) + (j + 1) * hei] - 0.0006944444444444444 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i)+(j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.0006944444444444444 * fft_matrix[(i + 3) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.0006944444444444444 * fft_matrix[(i + 3) + (j - 2) * hei] - 0.001388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.006944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.01388888888888889 * fft_matrix[(i)+(j - 1) * hei] + 0.01388888888888889 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(0, 4) = 0.0003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.009027777777777778 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.001388888888888889 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.002083333333333333 * fft_matrix[(i - 2) + (j)*hei] + 0.05416666666666667 * fft_matrix[(i - 1) + (j)*hei] + 0.1375 * fft_matrix[(i)+(j)*hei] + 0.05416666666666667 * fft_matrix[(i + 1) + (j)*hei] + 0.002083333333333333 * fft_matrix[(i + 2) + (j)*hei] - 0.001388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.03611111111111111 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.02291666666666667 * fft_matrix[(i)+(j - 2) * hei] - 0.09166666666666667 * fft_matrix[(i)+(j + 1) * hei] - 0.03611111111111111 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.001388888888888889 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.0003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.009027777777777778 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.02291666666666667 * fft_matrix[(i)+(j + 2) * hei] + 0.009027777777777778 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.0003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.009027777777777778 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.0003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.001388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.03611111111111111 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.09166666666666667 * fft_matrix[(i)+(j - 1) * hei] - 0.03611111111111111 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(1, 4) = 0.1041666666666667 * fft_matrix[(i + 1) + (j)*hei] - 0.01736111111111111 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.01041666666666667 * fft_matrix[(i - 2) + (j)*hei] - 0.1041666666666667 * fft_matrix[(i - 1) + (j)*hei] - 0.001736111111111111 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.01041666666666667 * fft_matrix[(i + 2) + (j)*hei] + 0.006944444444444444 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.06944444444444444 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.06944444444444444 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.001736111111111111 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.01736111111111111 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.01736111111111111 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.001736111111111111 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.01736111111111111 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.001736111111111111 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.006944444444444444 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.06944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.06944444444444444 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(2, 4) = 0.003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.006944444444444444 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.01388888888888889 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.02083333333333333 * fft_matrix[(i - 2) + (j)*hei] + 0.04166666666666667 * fft_matrix[(i - 1) + (j)*hei] - 0.125 * fft_matrix[(i)+(j)*hei] + 0.04166666666666667 * fft_matrix[(i + 1) + (j)*hei] + 0.02083333333333333 * fft_matrix[(i + 2) + (j)*hei] - 0.01388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.02777777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.02083333333333333 * fft_matrix[(i)+(j - 2) * hei] + 0.08333333333333333 * fft_matrix[(i)+(j + 1) * hei] - 0.02777777777777778 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.01388888888888889 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.02083333333333333 * fft_matrix[(i)+(j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.01388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.02777777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.08333333333333333 * fft_matrix[(i)+(j - 1) * hei] - 0.02777777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(3, 4) = 0.006944444444444444 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.01388888888888889 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.02083333333333333 * fft_matrix[(i - 2) + (j)*hei] + 0.04166666666666667 * fft_matrix[(i - 1) + (j)*hei] - 0.04166666666666667 * fft_matrix[(i + 1) + (j)*hei] + 0.02083333333333333 * fft_matrix[(i + 2) + (j)*hei] + 0.01388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.02777777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.02777777777777778 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.01388888888888889 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.01388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.02777777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.02777777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(4, 4) = 0.001736111111111111 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.01041666666666667 * fft_matrix[(i - 2) + (j)*hei] - 0.04166666666666667 * fft_matrix[(i - 1) + (j)*hei] + 0.0625 * fft_matrix[(i)+(j)*hei] - 0.04166666666666667 * fft_matrix[(i + 1) + (j)*hei] + 0.01041666666666667 * fft_matrix[(i + 2) + (j)*hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.02777777777777778 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.01041666666666667 * fft_matrix[(i)+(j - 2) * hei] - 0.04166666666666667 * fft_matrix[(i)+(j + 1) * hei] + 0.02777777777777778 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.001736111111111111 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.01041666666666667 * fft_matrix[(i)+(j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.001736111111111111 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.001736111111111111 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.02777777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.04166666666666667 * fft_matrix[(i)+(j - 1) * hei] + 0.02777777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(5, 4) = 0.001736111111111111 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.0003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.001388888888888889 * fft_matrix[(i + 3) + (j - 1) * hei] - 0.002083333333333333 * fft_matrix[(i - 2) + (j)*hei] + 0.01041666666666667 * fft_matrix[(i - 1) + (j)*hei] - 0.02083333333333333 * fft_matrix[(i)+(j)*hei] + 0.02083333333333333 * fft_matrix[(i + 1) + (j)*hei] - 0.01041666666666667 * fft_matrix[(i + 2) + (j)*hei] + 0.002083333333333333 * fft_matrix[(i + 3) + (j)*hei] + 0.001388888888888889 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.006944444444444444 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.003472222222222222 * fft_matrix[(i)+(j - 2) * hei] + 0.01388888888888889 * fft_matrix[(i)+(j + 1) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.001388888888888889 * fft_matrix[(i + 3) + (j + 1) * hei] - 0.0003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.001736111111111111 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.003472222222222222 * fft_matrix[(i)+(j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 1) + (j + 2) * hei] - 0.001736111111111111 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.0003472222222222222 * fft_matrix[(i + 3) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.001736111111111111 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.0003472222222222222 * fft_matrix[(i + 3) + (j - 2) * hei] + 0.001388888888888889 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.006944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.01388888888888889 * fft_matrix[(i)+(j - 1) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(0, 5) = 0.0003472222222222222 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.001805555555555556 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.00006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.0006944444444444444 * fft_matrix[(i - 2) + (j)*hei] - 0.01805555555555556 * fft_matrix[(i - 1) + (j)*hei] - 0.04583333333333333 * fft_matrix[(i)+(j)*hei] - 0.01805555555555556 * fft_matrix[(i + 1) + (j)*hei] - 0.0006944444444444444 * fft_matrix[(i + 2) + (j)*hei] + 0.0006944444444444444 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.01805555555555556 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.004583333333333333 * fft_matrix[(i)+(j - 2) * hei] + 0.04583333333333333 * fft_matrix[(i)+(j + 1) * hei] + 0.01805555555555556 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.0006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.0003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.009027777777777778 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.02291666666666667 * fft_matrix[(i)+(j + 2) * hei] - 0.009027777777777778 * fft_matrix[(i + 1) + (j + 2) * hei] - 0.0003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.001805555555555556 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.00006944444444444444 * fft_matrix[(i - 2) + (j + 3) * hei] + 0.001805555555555556 * fft_matrix[(i - 1) + (j + 3) * hei] + 0.004583333333333333 * fft_matrix[(i)+(j + 3) * hei] + 0.001805555555555556 * fft_matrix[(i + 1) + (j + 3) * hei] + 0.00006944444444444444 * fft_matrix[(i + 2) + (j + 3) * hei] - 0.00006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.0003472222222222222 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.009027777777777778 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.02291666666666667 * fft_matrix[(i)+(j - 1) * hei] + 0.009027777777777778 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(1, 5) = 0.0003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.003472222222222222 * fft_matrix[(i - 1) + (j - 2) * hei] + 0.001736111111111111 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.003472222222222222 * fft_matrix[(i - 2) + (j)*hei] + 0.03472222222222222 * fft_matrix[(i - 1) + (j)*hei] - 0.03472222222222222 * fft_matrix[(i + 1) + (j)*hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j)*hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.03472222222222222 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.03472222222222222 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.001736111111111111 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.01736111111111111 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.01736111111111111 * fft_matrix[(i + 1) + (j + 2) * hei] - 0.001736111111111111 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.0003472222222222222 * fft_matrix[(i - 2) + (j + 3) * hei] - 0.003472222222222222 * fft_matrix[(i - 1) + (j + 3) * hei] + 0.003472222222222222 * fft_matrix[(i + 1) + (j + 3) * hei] + 0.0003472222222222222 * fft_matrix[(i + 2) + (j + 3) * hei] - 0.0003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.001736111111111111 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.01736111111111111 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.01736111111111111 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(2, 5) = 0.003472222222222222 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.001388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.0006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j)*hei] - 0.01388888888888889 * fft_matrix[(i - 1) + (j)*hei] + 0.04166666666666667 * fft_matrix[(i)+(j)*hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j)*hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j)*hei] + 0.006944444444444444 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.01388888888888889 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.004166666666666667 * fft_matrix[(i)+(j - 2) * hei] - 0.04166666666666667 * fft_matrix[(i)+(j + 1) * hei] + 0.01388888888888889 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.02083333333333333 * fft_matrix[(i)+(j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.001388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.0006944444444444444 * fft_matrix[(i - 2) + (j + 3) * hei] + 0.001388888888888889 * fft_matrix[(i - 1) + (j + 3) * hei] - 0.004166666666666667 * fft_matrix[(i)+(j + 3) * hei] + 0.001388888888888889 * fft_matrix[(i + 1) + (j + 3) * hei] + 0.0006944444444444444 * fft_matrix[(i + 2) + (j + 3) * hei] - 0.0006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.003472222222222222 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.006944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.02083333333333333 * fft_matrix[(i)+(j - 1) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(3, 5) = 0.0006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.001388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.006944444444444444 * fft_matrix[(i - 2) + (j)*hei] - 0.01388888888888889 * fft_matrix[(i - 1) + (j)*hei] + 0.01388888888888889 * fft_matrix[(i + 1) + (j)*hei] - 0.006944444444444444 * fft_matrix[(i + 2) + (j)*hei] - 0.006944444444444444 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.01388888888888889 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.006944444444444444 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.006944444444444444 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.001388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.0006944444444444444 * fft_matrix[(i - 2) + (j + 3) * hei] + 0.001388888888888889 * fft_matrix[(i - 1) + (j + 3) * hei] - 0.001388888888888889 * fft_matrix[(i + 1) + (j + 3) * hei] + 0.0006944444444444444 * fft_matrix[(i + 2) + (j + 3) * hei] - 0.0006944444444444444 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.006944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(4, 5) = 0.001388888888888889 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.0003472222222222222 * fft_matrix[(i - 2) + (j - 2) * hei] + 0.001736111111111111 * fft_matrix[(i + 2) + (j - 1) * hei] - 0.003472222222222222 * fft_matrix[(i - 2) + (j)*hei] + 0.01388888888888889 * fft_matrix[(i - 1) + (j)*hei] - 0.02083333333333333 * fft_matrix[(i)+(j)*hei] + 0.01388888888888889 * fft_matrix[(i + 1) + (j)*hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j)*hei] + 0.003472222222222222 * fft_matrix[(i - 2) + (j + 1) * hei] - 0.01388888888888889 * fft_matrix[(i - 1) + (j + 1) * hei] - 0.002083333333333333 * fft_matrix[(i)+(j - 2) * hei] + 0.02083333333333333 * fft_matrix[(i)+(j + 1) * hei] - 0.01388888888888889 * fft_matrix[(i + 1) + (j + 1) * hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j + 1) * hei] - 0.001736111111111111 * fft_matrix[(i - 2) + (j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i - 1) + (j + 2) * hei] - 0.01041666666666667 * fft_matrix[(i)+(j + 2) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j + 2) * hei] - 0.001736111111111111 * fft_matrix[(i + 2) + (j + 2) * hei] + 0.001388888888888889 * fft_matrix[(i + 1) + (j - 2) * hei] + 0.0003472222222222222 * fft_matrix[(i - 2) + (j + 3) * hei] - 0.001388888888888889 * fft_matrix[(i - 1) + (j + 3) * hei] + 0.002083333333333333 * fft_matrix[(i)+(j + 3) * hei] - 0.001388888888888889 * fft_matrix[(i + 1) + (j + 3) * hei] + 0.0003472222222222222 * fft_matrix[(i + 2) + (j + 3) * hei] - 0.0003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] + 0.001736111111111111 * fft_matrix[(i - 2) + (j - 1) * hei] - 0.006944444444444444 * fft_matrix[(i - 1) + (j - 1) * hei] + 0.01041666666666667 * fft_matrix[(i)+(j - 1) * hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j - 1) * hei];
	bic_var[tid_self].InterpCoef_mat(5, 5) = 0.00006944444444444444 * fft_matrix[(i - 2) + (j - 2) * hei] - 0.0003472222222222222 * fft_matrix[(i - 1) + (j - 2) * hei] - 0.001736111111111111 * fft_matrix[(i + 2) + (j - 1) * hei] + 0.0003472222222222222 * fft_matrix[(i + 3) + (j - 1) * hei] + 0.0006944444444444444 * fft_matrix[(i - 2) + (j)*hei] - 0.003472222222222222 * fft_matrix[(i - 1) + (j)*hei] + 0.006944444444444444 * fft_matrix[(i)+(j)*hei] - 0.006944444444444444 * fft_matrix[(i + 1) + (j)*hei] + 0.003472222222222222 * fft_matrix[(i + 2) + (j)*hei] - 0.0006944444444444444 * fft_matrix[(i + 3) + (j)*hei] - 0.0006944444444444444 * fft_matrix[(i - 2) + (j + 1) * hei] + 0.003472222222222222 * fft_matrix[(i - 1) + (j + 1) * hei] + 0.0006944444444444444 * fft_matrix[(i)+(j - 2) * hei] - 0.006944444444444444 * fft_matrix[(i)+(j + 1) * hei] + 0.006944444444444444 * fft_matrix[(i + 1) + (j + 1) * hei] - 0.003472222222222222 * fft_matrix[(i + 2) + (j + 1) * hei] + 0.0006944444444444444 * fft_matrix[(i + 3) + (j + 1) * hei] + 0.0003472222222222222 * fft_matrix[(i - 2) + (j + 2) * hei] - 0.001736111111111111 * fft_matrix[(i - 1) + (j + 2) * hei] + 0.003472222222222222 * fft_matrix[(i)+(j + 2) * hei] - 0.003472222222222222 * fft_matrix[(i + 1) + (j + 2) * hei] + 0.001736111111111111 * fft_matrix[(i + 2) + (j + 2) * hei] - 0.0003472222222222222 * fft_matrix[(i + 3) + (j + 2) * hei] - 0.0006944444444444444 * fft_matrix[(i + 1) + (j - 2) * hei] - 0.00006944444444444444 * fft_matrix[(i - 2) + (j + 3) * hei] + 0.0003472222222222222 * fft_matrix[(i - 1) + (j + 3) * hei] - 0.0006944444444444444 * fft_matrix[(i)+(j + 3) * hei] + 0.0006944444444444444 * fft_matrix[(i + 1) + (j + 3) * hei] - 0.0003472222222222222 * fft_matrix[(i + 2) + (j + 3) * hei] + 0.00006944444444444444 * fft_matrix[(i + 3) + (j + 3) * hei] + 0.0003472222222222222 * fft_matrix[(i + 2) + (j - 2) * hei] - 0.00006944444444444444 * fft_matrix[(i + 3) + (j - 2) * hei] - 0.0003472222222222222 * fft_matrix[(i - 2) + (j - 1) * hei] + 0.001736111111111111 * fft_matrix[(i - 1) + (j - 1) * hei] - 0.003472222222222222 * fft_matrix[(i)+(j - 1) * hei] + 0.003472222222222222 * fft_matrix[(i + 1) + (j - 1) * hei];

}
__global__ void Get_initial_guass_float(float* Ref_Image, float* Cur_Image, float* Mask, float* Ref_Image_mean, float* Cur_Image_mean, 
	DIC_Result_2D_struct* Result, int wid, int hei, int window_R, int search_R, float Min_corr, Window_Cross_type cross)
{
	int tid = blockIdx.x * blockDim.x + threadIdx.x;
	int jj = tid / (hei);
	int ii = tid % (hei);

	if ((jj < 0) || (ii < 0) || (jj >= ((wid))) || (ii >= ((hei))))
	{
		return;
	}
	int tid_self = ii * wid + jj;
	Result[tid_self].valid = false;
	Result[tid_self].valid_first = false;
	if ((jj < window_R) || (ii < window_R) || (jj >= ((wid)-window_R)) || (ii >= ((hei)-window_R)))
	{
		Result[tid_self].error_type = DIC_failed_type::Out_of_borded;
		return;
	}
	if (!Mask[tid])
	{
		Result[tid_self].error_type = DIC_failed_type::Out_of_borded;
		return;
	}
	int left_pixel = jj - search_R;
	int up_pixel = ii - search_R;
	int right_pixel = jj + search_R;
	int down_pixel = ii + search_R;
	left_pixel = left_pixel < window_R ? window_R : left_pixel;
	up_pixel = up_pixel < window_R ? window_R : up_pixel;
	right_pixel = right_pixel > (wid - 1 - window_R) ? (wid - 1 - window_R) : right_pixel;
	down_pixel = down_pixel > (hei - 1 - window_R) ? (hei - 1 - window_R) : down_pixel;
	float corr_max = 0;
	int pixel_x = 0;
	int pixel_y = 0;
	int dual_R = window_R * window_R;
	for (int pp = left_pixel; pp <= right_pixel; pp++)
	{
		for (int qq = up_pixel; qq <= down_pixel; qq++)
		{
			float sum_mm = 0, sum_c = 0, sum_r = 0;
			for (int tt = pp - window_R; tt <= pp + window_R; tt++)
			{
				for (int ss = qq - window_R; ss <= qq + window_R; ss++)
				{
					if (cross == Window_Cross_type::Circle_type)
					{
						if (((ss - qq) * (ss - qq) + (tt - pp) * (tt - pp)) <= dual_R)
						{
							float sub_ref = Ref_Image[(ss - qq + ii) + (tt - pp + jj) * hei] - Ref_Image_mean[ii + jj * hei];
							float sub_cur = Cur_Image[ss + tt * hei] - Cur_Image_mean[qq + pp * hei];
							sum_mm += sub_ref * sub_cur;
							sum_r += sub_ref * sub_ref;
							sum_c += sub_cur * sub_cur;
						}
					}
					if (cross == Window_Cross_type::Square_type)
					{
						float sub_ref = Ref_Image[(ss - qq + ii) + (tt - pp + jj) * hei] - Ref_Image_mean[ii + jj * hei];
						float sub_cur = Cur_Image[ss + tt * hei] - Cur_Image_mean[qq + pp * hei];
						sum_mm += sub_ref * sub_cur;
						sum_r += sub_ref * sub_ref;
						sum_c += sub_cur * sub_cur;
					}

				}
			}
			float corr_now = sum_mm / sqrt(sum_r * sum_c);
			if (corr_now > corr_max)
			{
				corr_max = corr_now;
				pixel_x = qq;
				pixel_y = pp;
			}
		}
	}

	if (corr_max > Min_corr)
	{
		Result[tid_self].Cur_pixel.x = (float)pixel_x;
		Result[tid_self].Cur_pixel.y = (float)pixel_y;
		Result[tid_self].Displace_pixel.x = (float)pixel_x - (float)ii;
		Result[tid_self].Displace_pixel.y = (float)pixel_y - (float)jj;
		Result[tid_self].valid = false;
		Result[tid_self].valid_first = true;
	}
	else
	{
		Result[tid_self].error_type = DIC_failed_type::Out_of_init_zncc;
	}
}
__global__ void Get_icgn_float(float* Img_ref, float* Img_cur, Hess_struct * hess_ref, InterpCoef_struct * bic_ref, InterpCoef_struct * bic_cur,
	DIC_Result_2D_struct * Result, int wid, int hei, int window_R, int search_R, float Min_corr, float Min_error, Mean_struct* Cur_Image_mean,
	float stop_g, int max_iter, Window_Cross_type cross, Interpolation_method interp)
{
	int tid = blockIdx.x * blockDim.x + threadIdx.x;
	int jj = tid / (hei);
	int ii = tid % (hei);

	if ((jj < 0) || (ii < 0) || (jj >= ((wid))) || (ii >= ((hei))))
	{
		return;
	}
	int tid_self = ii * wid + jj;

	Result[tid_self].valid = false;
	if ((jj < window_R) || (ii < window_R) || (jj >= ((wid)-window_R)) || (ii >= ((hei)-window_R)))
	{
		Result[tid_self].error_type = DIC_failed_type::Out_of_borded;
		return;
	}
	if (!Result[tid_self].valid_first)
	{
		return;
	}
	if (!hess_ref[tid_self].valid)
	{
		Result[tid_self].error_type = DIC_failed_type::Out_of_borded;
		return;
	}
	float f2, f3, f4, f5, f6;
	float v1, v2, v3, v4, v5, v6;
	float G21, G31, G32, G41, G42, G43, G51, G52, G53, G54, G61, G62, G63, G64, G65;
	float L21, L31, L32, L41, L42, L43, L51, L52, L53, L54, L61, L62, L63, L64, L65;
	float D11, D22, D33, D44, D55, D66;
	D11 = hess_ref[tid_self].Hess_mat(0, 0);
	G21 = hess_ref[tid_self].Hess_mat(1, 0);
	G31 = hess_ref[tid_self].Hess_mat(2, 0);
	G41 = hess_ref[tid_self].Hess_mat(3, 0);
	G51 = hess_ref[tid_self].Hess_mat(4, 0);
	G61 = hess_ref[tid_self].Hess_mat(5, 0);
	L21 = G21 / D11;
	L31 = G31 / D11;
	L41 = G41 / D11;
	L51 = G51 / D11;
	L61 = G61 / D11;
	D22 = hess_ref[tid_self].Hess_mat(1, 1) - L21 * G21;
	G32 = hess_ref[tid_self].Hess_mat(2, 1) - G31 * L21;
	G42 = hess_ref[tid_self].Hess_mat(3, 1) - G41 * L21;
	G52 = hess_ref[tid_self].Hess_mat(4, 1) - G51 * L21;
	G62 = hess_ref[tid_self].Hess_mat(5, 1) - G61 * L21;
	L32 = G32 / D22;
	L42 = G42 / D22;
	L52 = G52 / D22;
	L62 = G62 / D22;
	D33 = hess_ref[tid_self].Hess_mat(2, 2) - L31 * G31 - L32 * G32;
	G43 = hess_ref[tid_self].Hess_mat(3, 2) - G41 * L31 - G42 * L32;
	G53 = hess_ref[tid_self].Hess_mat(4, 2) - G51 * L31 - G52 * L32;
	G63 = hess_ref[tid_self].Hess_mat(5, 2) - G61 * L31 - G62 * L32;
	L43 = G43 / D33;
	L53 = G53 / D33;
	L63 = G63 / D33;
	D44 = hess_ref[tid_self].Hess_mat(3, 3) - L41 * G41 - L42 * G42 - L43 * G43;
	G54 = hess_ref[tid_self].Hess_mat(4, 3) - G51 * L41 - G52 * L42 - G53 * L43;
	G64 = hess_ref[tid_self].Hess_mat(5, 3) - G61 * L41 - G62 * L42 - G63 * L43;
	L54 = G54 / D44;
	L64 = G64 / D44;
	D55 = hess_ref[tid_self].Hess_mat(4, 4) - L51 * G51 - L52 * G52 - L53 * G53 - L54 * G54;
	G65 = hess_ref[tid_self].Hess_mat(5, 4) - G61 * L51 - G62 * L52 - G63 * L53 - G64 * L54;
	L65 = G65 / D55;
	D66 = hess_ref[tid_self].Hess_mat(5, 5) - L61 * G61 - L62 * G62 - L63 * G63 - L64 * G64 - L65 * G65;
	int dual_R = window_R * window_R;
	int iter_now = 0;
	bool success = true;
	float Num_weight_global = 0;
	float vl_now;
	int temp_var_ind;
	float params_temp[6];
	float delta_params[6];
	float add_v, add_u, add_dvp1, add_dvp2, add_dup1, add_dup2;
	float denominator;
	float delta_x, delta_y;
	float tran_x, tran_y;
	int tran_x_floor, tran_y_floor;
	float tran_x_delta, tran_y_delta;
	float mean_value = 0;
	float dev_value = 0;
	float Num_weight = 0;
	extern float* update_image;
	float params[10] = { ii, jj, Result[tid_self].Displace_pixel.x, Result[tid_self].Displace_pixel.y
							, Result[tid_self].dudp1, Result[tid_self].dudp2, Result[tid_self].dvdp1, Result[tid_self].dvdp2, 0, 1000 };
	switch (interp)
	{
	case Neareast_Interpolation:
	{
		switch (cross)
		{
		case Square_type:
		{
			while ((iter_now++) < max_iter && params[9] > stop_g && success)
			{
				mean_value = 0;
				dev_value = 0;
				Num_weight = 0;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
						tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;
						tran_x_floor = round(tran_x);
						tran_y_floor = round(tran_y);
						if (tran_x_floor < 0 || tran_y_floor < 0 ||
							tran_x_floor >= hei || tran_y_floor >= wid)
						{
							Result[tid_self].error_type = DIC_failed_type::Out_of_borded;
							return;
						}
						temp_var_ind = tran_x_floor + tran_y_floor * hei;
						vl_now = Img_cur[temp_var_ind];
						mean_value += vl_now;

						Num_weight = Num_weight + 1;
					}
				}
				Num_weight_global = Num_weight;
				mean_value /= Num_weight;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
						tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;
						tran_x_floor = round(tran_x);
						tran_y_floor = round(tran_y);
						temp_var_ind = tran_x_floor + tran_y_floor * hei;
						vl_now = Img_cur[temp_var_ind];
						dev_value += powf(vl_now - mean_value, 2);
					}
				}
				dev_value = sqrt(dev_value);
				if (dev_value > 0)
				{
					dev_value = 1 / dev_value;
				}
				else
				{
					Result[tid_self].error_type = DIC_failed_type::No_texture;
					return;
				}
				float grad_cof[6];
				grad_cof[0] = 0;
				grad_cof[1] = 0;
				grad_cof[2] = 0;
				grad_cof[3] = 0;
				grad_cof[4] = 0;
				grad_cof[5] = 0;
				params[8] = 0;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
						tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

						tran_x_floor = round(tran_x);
						tran_y_floor = round(tran_y);
						temp_var_ind = tran_x_floor + tran_y_floor * hei;
						vl_now = Img_cur[temp_var_ind];
						float  norm_diff = (Img_ref[pp + qq * hei] - hess_ref[tid_self].mean_val) * hess_ref[tid_self].dev_val
							- (vl_now - mean_value) * dev_value;

						grad_cof[0] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0);
						grad_cof[1] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1);
						grad_cof[2] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0) * delta_x;
						grad_cof[3] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0) * delta_y;
						grad_cof[4] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1) * delta_x;
						grad_cof[5] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1) * delta_y;
						params[8] += powf(norm_diff, 2);
					}
				}
				for (int ss = 0; ss < 6; ss++)
				{
					grad_cof[ss] = -2.0 * grad_cof[ss] * hess_ref[tid_self].dev_val;
				}
				params_temp[0] = grad_cof[0];
				params_temp[1] = grad_cof[1] - L21 * params_temp[0];
				params_temp[2] = grad_cof[2] - L31 * params_temp[0] - L32 * params_temp[1];
				params_temp[3] = grad_cof[3] - L41 * params_temp[0] - L42 * params_temp[1] - L43 * params_temp[2];
				params_temp[4] = grad_cof[4] - L51 * params_temp[0] - L52 * params_temp[1] - L53 * params_temp[2] - L54 * params_temp[3];
				params_temp[5] = grad_cof[5] - L61 * params_temp[0] - L62 * params_temp[1] - L63 * params_temp[2] - L64 * params_temp[3] - L65 * params_temp[4];
				delta_params[5] = params_temp[5] / D66;
				delta_params[4] = params_temp[4] / D55 - L65 * delta_params[5];
				delta_params[3] = params_temp[3] / D44 - L54 * delta_params[4] - L64 * delta_params[5];
				delta_params[2] = params_temp[2] / D33 - L43 * delta_params[3] - L53 * delta_params[4] - L63 * delta_params[5];
				delta_params[1] = params_temp[1] / D22 - L32 * delta_params[2] - L42 * delta_params[3] - L52 * delta_params[4] - L62 * delta_params[5];
				delta_params[0] = params_temp[0] / D11 - L21 * delta_params[1] - L31 * delta_params[2] - L41 * delta_params[3] - L51 * delta_params[4] - L61 * delta_params[5];

				params[9] = sqrtf(delta_params[0] * delta_params[0] + delta_params[1] * delta_params[1] + delta_params[2] * delta_params[2]
					+ delta_params[3] * delta_params[3] + delta_params[4] * delta_params[4] + delta_params[5] * delta_params[5]);
				denominator = delta_params[5] + delta_params[2] + delta_params[5] * delta_params[2] - delta_params[4] * delta_params[3] + 1;
				if (denominator == 0)
				{
					Result[tid_self].error_type = DIC_failed_type::No_texture;
					return;
				}
				add_v = params[2];
				add_u = params[3];
				add_dvp1 = params[4];
				add_dvp2 = params[5];
				add_dup1 = params[6];
				add_dup2 = params[7];

				params[2] = add_v - ((add_dvp1 + 1) * (delta_params[0] * (1 + delta_params[5]) - delta_params[1] * delta_params[3]) +
					add_dvp2 * (delta_params[1] * (1 + delta_params[2]) - delta_params[0] * delta_params[4])) / denominator;
				params[3] = add_u - ((add_dup2 + 1) * (delta_params[1] * (1 + delta_params[2]) - delta_params[0] * delta_params[4]) +
					add_dup1 * (delta_params[0] * (1 + delta_params[5]) - delta_params[1] * delta_params[3])) / denominator;
				params[4] = ((delta_params[5] + 1) * (add_dvp1 + 1) - delta_params[4] * add_dvp2) / denominator - 1;
				params[5] = (add_dvp2 * (delta_params[2] + 1) - delta_params[3] * (add_dvp1 + 1)) / denominator;
				params[6] = (add_dup1 * (delta_params[5] + 1) - delta_params[4] * (add_dup2 + 1)) / denominator;
				params[7] = ((delta_params[2] + 1) * (add_dup2 + 1) - delta_params[3] * add_dup1) / denominator - 1;
			}
		}
		break;
		default:
		{
			while ((iter_now++) < max_iter && params[9] > stop_g && success)
			{
				mean_value = 0;
				dev_value = 0;
				Num_weight = 0;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						if (((pp - ii) * (pp - ii) + (qq - jj) * (qq - jj)) <= dual_R)
						{
							delta_x = pp - ii;
							delta_y = qq - jj;
							tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
							tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;
							tran_x_floor = round(tran_x);
							tran_y_floor = round(tran_y);
							if (tran_x_floor < 0 || tran_y_floor < 0 ||
								tran_x_floor >= hei || tran_y_floor >= wid)
							{
								Result[tid_self].error_type = DIC_failed_type::Out_of_borded;
								return;
							}
							temp_var_ind = tran_x_floor + tran_y_floor * hei;
							vl_now = Img_cur[temp_var_ind];
							mean_value += vl_now;
							Num_weight = Num_weight + 1;
						}
					}
				}
				Num_weight_global = Num_weight;
				mean_value /= Num_weight;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						if (((pp - ii) * (pp - ii) + (qq - jj) * (qq - jj)) <= dual_R)
						{
							delta_x = pp - ii;
							delta_y = qq - jj;
							tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
							tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

							tran_x_floor = round(tran_x);
							tran_y_floor = round(tran_y);
							temp_var_ind = tran_x_floor + tran_y_floor * hei;
							vl_now = Img_cur[temp_var_ind];
							dev_value += powf(vl_now - mean_value, 2);
						}
					}
				}
				dev_value = sqrt(dev_value);
				if (dev_value > 0)
				{
					dev_value = 1 / dev_value;
				}
				else
				{
					Result[tid_self].error_type = DIC_failed_type::No_texture;
					return;
				}
				float grad_cof[6];
				grad_cof[0] = 0;
				grad_cof[1] = 0;
				grad_cof[2] = 0;
				grad_cof[3] = 0;
				grad_cof[4] = 0;
				grad_cof[5] = 0;
				params[8] = 0;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						if (((pp - ii) * (pp - ii) + (qq - jj) * (qq - jj)) <= dual_R)
						{
							delta_x = pp - ii;
							delta_y = qq - jj;
							tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
							tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

							tran_x_floor = round(tran_x);
							tran_y_floor = round(tran_y);
							temp_var_ind = tran_x_floor + tran_y_floor * hei;
							vl_now = Img_cur[temp_var_ind];
							float  norm_diff = (Img_ref[pp + qq * hei] - hess_ref[tid_self].mean_val) * hess_ref[tid_self].dev_val
								- (vl_now - mean_value) * dev_value;

							grad_cof[0] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0);
							grad_cof[1] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1);
							grad_cof[2] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0) * delta_x;
							grad_cof[3] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0) * delta_y;
							grad_cof[4] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1) * delta_x;
							grad_cof[5] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1) * delta_y;
							params[8] += powf(norm_diff, 2);
						}
					}
				}
				for (int ss = 0; ss < 6; ss++)
				{
					grad_cof[ss] = -2.0 * grad_cof[ss] * hess_ref[tid_self].dev_val;
				}
				params_temp[0] = grad_cof[0];
				params_temp[1] = grad_cof[1] - L21 * params_temp[0];
				params_temp[2] = grad_cof[2] - L31 * params_temp[0] - L32 * params_temp[1];
				params_temp[3] = grad_cof[3] - L41 * params_temp[0] - L42 * params_temp[1] - L43 * params_temp[2];
				params_temp[4] = grad_cof[4] - L51 * params_temp[0] - L52 * params_temp[1] - L53 * params_temp[2] - L54 * params_temp[3];
				params_temp[5] = grad_cof[5] - L61 * params_temp[0] - L62 * params_temp[1] - L63 * params_temp[2] - L64 * params_temp[3] - L65 * params_temp[4];
				delta_params[5] = params_temp[5] / D66;
				delta_params[4] = params_temp[4] / D55 - L65 * delta_params[5];
				delta_params[3] = params_temp[3] / D44 - L54 * delta_params[4] - L64 * delta_params[5];
				delta_params[2] = params_temp[2] / D33 - L43 * delta_params[3] - L53 * delta_params[4] - L63 * delta_params[5];
				delta_params[1] = params_temp[1] / D22 - L32 * delta_params[2] - L42 * delta_params[3] - L52 * delta_params[4] - L62 * delta_params[5];
				delta_params[0] = params_temp[0] / D11 - L21 * delta_params[1] - L31 * delta_params[2] - L41 * delta_params[3] - L51 * delta_params[4] - L61 * delta_params[5];

				params[9] = sqrtf(delta_params[0] * delta_params[0] + delta_params[1] * delta_params[1] + delta_params[2] * delta_params[2]
					+ delta_params[3] * delta_params[3] + delta_params[4] * delta_params[4] + delta_params[5] * delta_params[5]);
				denominator = delta_params[5] + delta_params[2] + delta_params[5] * delta_params[2] - delta_params[4] * delta_params[3] + 1;
				if (denominator == 0)
				{
					Result[tid_self].error_type = DIC_failed_type::Gradient_explosion;
					return;
				}
				add_v = params[2];
				add_u = params[3];
				add_dvp1 = params[4];
				add_dvp2 = params[5];
				add_dup1 = params[6];
				add_dup2 = params[7];

				params[2] = add_v - ((add_dvp1 + 1) * (delta_params[0] * (1 + delta_params[5]) - delta_params[1] * delta_params[3]) +
					add_dvp2 * (delta_params[1] * (1 + delta_params[2]) - delta_params[0] * delta_params[4])) / denominator;
				params[3] = add_u - ((add_dup2 + 1) * (delta_params[1] * (1 + delta_params[2]) - delta_params[0] * delta_params[4]) +
					add_dup1 * (delta_params[0] * (1 + delta_params[5]) - delta_params[1] * delta_params[3])) / denominator;
				params[4] = ((delta_params[5] + 1) * (add_dvp1 + 1) - delta_params[4] * add_dvp2) / denominator - 1;
				params[5] = (add_dvp2 * (delta_params[2] + 1) - delta_params[3] * (add_dvp1 + 1)) / denominator;
				params[6] = (add_dup1 * (delta_params[5] + 1) - delta_params[4] * (add_dup2 + 1)) / denominator;
				params[7] = ((delta_params[2] + 1) * (add_dup2 + 1) - delta_params[3] * add_dup1) / denominator - 1;
			}
		}
		break;
		}
	}
		break;
	case Liner_Interpolation:
	{
		switch (cross)
		{
		case Square_type:
		{
			while ((iter_now++) < max_iter && params[9] > stop_g && success)
			{
				mean_value = 0;
				dev_value = 0;
				Num_weight = 0;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
						tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

						tran_x_floor = floor(tran_x);
						tran_y_floor = floor(tran_y);
						if (tran_x_floor < 0 || tran_y_floor < 0 ||
							tran_x_floor >= hei || tran_y_floor >= wid)
						{
							Result[tid_self].error_type = DIC_failed_type::Out_of_borded;
							return;
						}
						tran_x_delta = tran_x - (float)tran_x_floor;
						tran_y_delta = tran_y - (float)tran_y_floor;
						temp_var_ind = tran_x_floor * wid + tran_y_floor;
						if (!bic_cur[temp_var_ind].valid)
						{
							Result[tid_self].error_type = DIC_failed_type::Out_of_borded;
							return;
						}
						f2 = tran_x_delta;
						v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 0) * f2;
						v2 = bic_cur[temp_var_ind].InterpCoef_mat(0, 1) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2;

						vl_now = v2;
						vl_now = vl_now * tran_y_delta + v1;
						mean_value += vl_now;

						Num_weight = Num_weight + 1;
					}
				}
				Num_weight_global = Num_weight;
				mean_value /= Num_weight;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
						tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

						tran_x_floor = floor(tran_x);
						tran_y_floor = floor(tran_y);
						tran_x_delta = tran_x - (float)tran_x_floor;
						tran_y_delta = tran_y - (float)tran_y_floor;
						temp_var_ind = tran_x_floor * wid + tran_y_floor;
						f2 = tran_x_delta;
						v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 0) * f2;
						v2 = bic_cur[temp_var_ind].InterpCoef_mat(0, 1) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2;

						vl_now = v2;
						vl_now = vl_now * tran_y_delta + v1;
						dev_value += powf(vl_now - mean_value, 2);
					}
				}
				dev_value = sqrt(dev_value);
				if (dev_value > 0)
				{
					dev_value = 1 / dev_value;
				}
				else
				{
					Result[tid_self].error_type = DIC_failed_type::No_texture;
					return;
				}
				float grad_cof[6];
				grad_cof[0] = 0;
				grad_cof[1] = 0;
				grad_cof[2] = 0;
				grad_cof[3] = 0;
				grad_cof[4] = 0;
				grad_cof[5] = 0;
				params[8] = 0;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
						tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

						tran_x_floor = floor(tran_x);
						tran_y_floor = floor(tran_y);
						tran_x_delta = tran_x - (float)tran_x_floor;
						tran_y_delta = tran_y - (float)tran_y_floor;
						temp_var_ind = tran_x_floor * wid + tran_y_floor;
						f2 = tran_x_delta;
						v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 0) * f2;
						v2 = bic_cur[temp_var_ind].InterpCoef_mat(0, 1) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2;

						vl_now = v2;
						vl_now = vl_now * tran_y_delta + v1;
						float  norm_diff = (Img_ref[pp + qq * hei] - hess_ref[tid_self].mean_val) * hess_ref[tid_self].dev_val
							- (vl_now - mean_value) * dev_value;

						grad_cof[0] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0);
						grad_cof[1] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1);
						grad_cof[2] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0) * delta_x;
						grad_cof[3] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0) * delta_y;
						grad_cof[4] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1) * delta_x;
						grad_cof[5] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1) * delta_y;
						params[8] += powf(norm_diff, 2);
					}
				}
				for (int ss = 0; ss < 6; ss++)
				{
					grad_cof[ss] = -2.0 * grad_cof[ss] * hess_ref[tid_self].dev_val;
				}
				params_temp[0] = grad_cof[0];
				params_temp[1] = grad_cof[1] - L21 * params_temp[0];
				params_temp[2] = grad_cof[2] - L31 * params_temp[0] - L32 * params_temp[1];
				params_temp[3] = grad_cof[3] - L41 * params_temp[0] - L42 * params_temp[1] - L43 * params_temp[2];
				params_temp[4] = grad_cof[4] - L51 * params_temp[0] - L52 * params_temp[1] - L53 * params_temp[2] - L54 * params_temp[3];
				params_temp[5] = grad_cof[5] - L61 * params_temp[0] - L62 * params_temp[1] - L63 * params_temp[2] - L64 * params_temp[3] - L65 * params_temp[4];
				delta_params[5] = params_temp[5] / D66;
				delta_params[4] = params_temp[4] / D55 - L65 * delta_params[5];
				delta_params[3] = params_temp[3] / D44 - L54 * delta_params[4] - L64 * delta_params[5];
				delta_params[2] = params_temp[2] / D33 - L43 * delta_params[3] - L53 * delta_params[4] - L63 * delta_params[5];
				delta_params[1] = params_temp[1] / D22 - L32 * delta_params[2] - L42 * delta_params[3] - L52 * delta_params[4] - L62 * delta_params[5];
				delta_params[0] = params_temp[0] / D11 - L21 * delta_params[1] - L31 * delta_params[2] - L41 * delta_params[3] - L51 * delta_params[4] - L61 * delta_params[5];

				params[9] = sqrtf(delta_params[0] * delta_params[0] + delta_params[1] * delta_params[1] + delta_params[2] * delta_params[2]
					+ delta_params[3] * delta_params[3] + delta_params[4] * delta_params[4] + delta_params[5] * delta_params[5]);
				denominator = delta_params[5] + delta_params[2] + delta_params[5] * delta_params[2] - delta_params[4] * delta_params[3] + 1;
				if (denominator == 0)
				{
					Result[tid_self].error_type = DIC_failed_type::Gradient_explosion;
					return;
				}
				add_v = params[2];
				add_u = params[3];
				add_dvp1 = params[4];
				add_dvp2 = params[5];
				add_dup1 = params[6];
				add_dup2 = params[7];

				params[2] = add_v - ((add_dvp1 + 1) * (delta_params[0] * (1 + delta_params[5]) - delta_params[1] * delta_params[3]) +
					add_dvp2 * (delta_params[1] * (1 + delta_params[2]) - delta_params[0] * delta_params[4])) / denominator;
				params[3] = add_u - ((add_dup2 + 1) * (delta_params[1] * (1 + delta_params[2]) - delta_params[0] * delta_params[4]) +
					add_dup1 * (delta_params[0] * (1 + delta_params[5]) - delta_params[1] * delta_params[3])) / denominator;
				params[4] = ((delta_params[5] + 1) * (add_dvp1 + 1) - delta_params[4] * add_dvp2) / denominator - 1;
				params[5] = (add_dvp2 * (delta_params[2] + 1) - delta_params[3] * (add_dvp1 + 1)) / denominator;
				params[6] = (add_dup1 * (delta_params[5] + 1) - delta_params[4] * (add_dup2 + 1)) / denominator;
				params[7] = ((delta_params[2] + 1) * (add_dup2 + 1) - delta_params[3] * add_dup1) / denominator - 1;
			}
		}
		break;
		default:
		{
			while ((iter_now++) < max_iter && params[9] > stop_g && success)
			{
				mean_value = 0;
				dev_value = 0;
				Num_weight = 0;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						if (((pp - ii) * (pp - ii) + (qq - jj) * (qq - jj)) <= dual_R)
						{
							tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
							tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

							tran_x_floor = floor(tran_x);
							tran_y_floor = floor(tran_y);
							if (tran_x_floor < 0 || tran_y_floor < 0 ||
								tran_x_floor >= hei || tran_y_floor >= wid)
							{
								Result[tid_self].error_type = DIC_failed_type::Out_of_borded;
								return;
							}
							tran_x_delta = tran_x - (float)tran_x_floor;
							tran_y_delta = tran_y - (float)tran_y_floor;
							temp_var_ind = tran_x_floor * wid + tran_y_floor;
							if (!bic_cur[temp_var_ind].valid)
							{
								Result[tid_self].error_type = DIC_failed_type::Out_of_borded;
								return;
							}
							f2 = tran_x_delta;
							v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 0) * f2;
							v2 = bic_cur[temp_var_ind].InterpCoef_mat(0, 1) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2;

							vl_now = v2;
							vl_now = vl_now * tran_y_delta + v1;
							mean_value += vl_now;
							Num_weight = Num_weight + 1;
						}
					}
				}
				Num_weight_global = Num_weight;
				mean_value /= Num_weight;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						if (((pp - ii) * (pp - ii) + (qq - jj) * (qq - jj)) <= dual_R)
						{
							tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
							tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

							tran_x_floor = floor(tran_x);
							tran_y_floor = floor(tran_y);
							tran_x_delta = tran_x - (float)tran_x_floor;
							tran_y_delta = tran_y - (float)tran_y_floor;
							temp_var_ind = tran_x_floor * wid + tran_y_floor;
							f2 = tran_x_delta;
							v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 0) * f2;
							v2 = bic_cur[temp_var_ind].InterpCoef_mat(0, 1) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2;

							vl_now = v2;
							vl_now = vl_now * tran_y_delta + v1;
							dev_value += powf(vl_now - mean_value, 2);

						}
					}
				}
				dev_value = sqrt(dev_value);
				if (dev_value > 0)
				{
					dev_value = 1 / dev_value;
				}
				else
				{
					Result[tid_self].error_type = DIC_failed_type::No_texture;
					return;
				}
				float grad_cof[6];
				grad_cof[0] = 0;
				grad_cof[1] = 0;
				grad_cof[2] = 0;
				grad_cof[3] = 0;
				grad_cof[4] = 0;
				grad_cof[5] = 0;
				params[8] = 0;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						if (((pp - ii) * (pp - ii) + (qq - jj) * (qq - jj)) <= dual_R)
						{
							tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
							tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

							tran_x_floor = floor(tran_x);
							tran_y_floor = floor(tran_y);
							tran_x_delta = tran_x - (float)tran_x_floor;
							tran_y_delta = tran_y - (float)tran_y_floor;
							temp_var_ind = tran_x_floor * wid + tran_y_floor;
							f2 = tran_x_delta;
							v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 0) * f2;
							v2 = bic_cur[temp_var_ind].InterpCoef_mat(0, 1) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2;

							vl_now = v2;
							vl_now = vl_now * tran_y_delta + v1;
							float  norm_diff = (Img_ref[pp + qq * hei] - hess_ref[tid_self].mean_val) * hess_ref[tid_self].dev_val
								- (vl_now - mean_value) * dev_value;
							grad_cof[0] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0);
							grad_cof[1] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1);
							grad_cof[2] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0) * delta_x;
							grad_cof[3] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0) * delta_y;
							grad_cof[4] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1) * delta_x;
							grad_cof[5] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1) * delta_y;
							params[8] += powf(norm_diff, 2);
						}
					}
				}
				for (int ss = 0; ss < 6; ss++)
				{
					grad_cof[ss] = -2.0 * grad_cof[ss] * hess_ref[tid_self].dev_val;
				}
				params_temp[0] = grad_cof[0];
				params_temp[1] = grad_cof[1] - L21 * params_temp[0];
				params_temp[2] = grad_cof[2] - L31 * params_temp[0] - L32 * params_temp[1];
				params_temp[3] = grad_cof[3] - L41 * params_temp[0] - L42 * params_temp[1] - L43 * params_temp[2];
				params_temp[4] = grad_cof[4] - L51 * params_temp[0] - L52 * params_temp[1] - L53 * params_temp[2] - L54 * params_temp[3];
				params_temp[5] = grad_cof[5] - L61 * params_temp[0] - L62 * params_temp[1] - L63 * params_temp[2] - L64 * params_temp[3] - L65 * params_temp[4];
				delta_params[5] = params_temp[5] / D66;
				delta_params[4] = params_temp[4] / D55 - L65 * delta_params[5];
				delta_params[3] = params_temp[3] / D44 - L54 * delta_params[4] - L64 * delta_params[5];
				delta_params[2] = params_temp[2] / D33 - L43 * delta_params[3] - L53 * delta_params[4] - L63 * delta_params[5];
				delta_params[1] = params_temp[1] / D22 - L32 * delta_params[2] - L42 * delta_params[3] - L52 * delta_params[4] - L62 * delta_params[5];
				delta_params[0] = params_temp[0] / D11 - L21 * delta_params[1] - L31 * delta_params[2] - L41 * delta_params[3] - L51 * delta_params[4] - L61 * delta_params[5];

				params[9] = sqrtf(delta_params[0] * delta_params[0] + delta_params[1] * delta_params[1] + delta_params[2] * delta_params[2]
					+ delta_params[3] * delta_params[3] + delta_params[4] * delta_params[4] + delta_params[5] * delta_params[5]);
				denominator = delta_params[5] + delta_params[2] + delta_params[5] * delta_params[2] - delta_params[4] * delta_params[3] + 1;
				if (denominator == 0)
				{
					Result[tid_self].error_type = DIC_failed_type::Gradient_explosion;
					return;
				}
				add_v = params[2];
				add_u = params[3];
				add_dvp1 = params[4];
				add_dvp2 = params[5];
				add_dup1 = params[6];
				add_dup2 = params[7];

				params[2] = add_v - ((add_dvp1 + 1) * (delta_params[0] * (1 + delta_params[5]) - delta_params[1] * delta_params[3]) +
					add_dvp2 * (delta_params[1] * (1 + delta_params[2]) - delta_params[0] * delta_params[4])) / denominator;
				params[3] = add_u - ((add_dup2 + 1) * (delta_params[1] * (1 + delta_params[2]) - delta_params[0] * delta_params[4]) +
					add_dup1 * (delta_params[0] * (1 + delta_params[5]) - delta_params[1] * delta_params[3])) / denominator;
				params[4] = ((delta_params[5] + 1) * (add_dvp1 + 1) - delta_params[4] * add_dvp2) / denominator - 1;
				params[5] = (add_dvp2 * (delta_params[2] + 1) - delta_params[3] * (add_dvp1 + 1)) / denominator;
				params[6] = (add_dup1 * (delta_params[5] + 1) - delta_params[4] * (add_dup2 + 1)) / denominator;
				params[7] = ((delta_params[2] + 1) * (add_dup2 + 1) - delta_params[3] * add_dup1) / denominator - 1;
			}
		}
		break;
		}
	}
		break;
	case Cubic_Interpolation:
	{
		switch (cross)
		{
		case Square_type:
		{
			while ((iter_now++) < max_iter && params[9] > stop_g && success)
			{
				mean_value = 0;
				dev_value = 0;
				Num_weight = 0;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
						tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

						tran_x_floor = floor(tran_x);
						tran_y_floor = floor(tran_y);
						if (tran_x_floor < 0 || tran_y_floor < 0 ||
							tran_x_floor >= hei || tran_y_floor >= wid)
						{
							Result[tid_self].error_type = DIC_failed_type::Out_of_borded;
							return;
						}
						tran_x_delta = tran_x - (float)tran_x_floor;
						tran_y_delta = tran_y - (float)tran_y_floor;
						temp_var_ind = tran_x_floor * wid + tran_y_floor;
						if (!bic_cur[temp_var_ind].valid)
						{
							Result[tid_self].error_type = DIC_failed_type::Out_of_borded;
							return;
						}
						f2 = tran_y_delta;
						f3 = f2 * tran_y_delta;
						f4 = f3 * tran_y_delta;
						v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(0, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(0, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(0, 3) * f4;
						v2 = bic_cur[temp_var_ind].InterpCoef_mat(1, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(1, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(1, 3) * f4;
						v3 = bic_cur[temp_var_ind].InterpCoef_mat(2, 0) + bic_cur[temp_var_ind].InterpCoef_mat(2, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(2, 3) * f4;
						v4 = bic_cur[temp_var_ind].InterpCoef_mat(3, 0) + bic_cur[temp_var_ind].InterpCoef_mat(3, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(3, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 3) * f4;

						vl_now = v4;
						vl_now = vl_now * tran_x_delta + v3;
						vl_now = vl_now * tran_x_delta + v2;
						vl_now = vl_now * tran_x_delta + v1;
						mean_value += vl_now;
						Num_weight = Num_weight + 1;
					}
				}
				Num_weight_global = Num_weight;
				mean_value /= Num_weight;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
						tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

						tran_x_floor = floor(tran_x);
						tran_y_floor = floor(tran_y);
						tran_x_delta = tran_x - (float)tran_x_floor;
						tran_y_delta = tran_y - (float)tran_y_floor;
						temp_var_ind = tran_x_floor * wid + tran_y_floor;
						f2 = tran_y_delta;
						f3 = f2 * tran_y_delta;
						f4 = f3 * tran_y_delta;
						v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(0, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(0, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(0, 3) * f4;
						v2 = bic_cur[temp_var_ind].InterpCoef_mat(1, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(1, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(1, 3) * f4;
						v3 = bic_cur[temp_var_ind].InterpCoef_mat(2, 0) + bic_cur[temp_var_ind].InterpCoef_mat(2, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(2, 3) * f4;
						v4 = bic_cur[temp_var_ind].InterpCoef_mat(3, 0) + bic_cur[temp_var_ind].InterpCoef_mat(3, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(3, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 3) * f4;

						vl_now = v4;
						vl_now = vl_now * tran_x_delta + v3;
						vl_now = vl_now * tran_x_delta + v2;
						vl_now = vl_now * tran_x_delta + v1;
						dev_value += powf(vl_now - mean_value, 2);
					}
				}
				dev_value = sqrt(dev_value);
				if (dev_value > 0)
				{
					dev_value = 1 / dev_value;
				}
				else
				{
					Result[tid_self].error_type = DIC_failed_type::No_texture;
					return;
				}
				float grad_cof[6];
				grad_cof[0] = 0;
				grad_cof[1] = 0;
				grad_cof[2] = 0;
				grad_cof[3] = 0;
				grad_cof[4] = 0;
				grad_cof[5] = 0;
				params[8] = 0;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
						tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

						tran_x_floor = floor(tran_x);
						tran_y_floor = floor(tran_y);
						tran_x_delta = tran_x - (float)tran_x_floor;
						tran_y_delta = tran_y - (float)tran_y_floor;
						temp_var_ind = tran_x_floor * wid + tran_y_floor;
						f2 = tran_y_delta;
						f3 = f2 * tran_y_delta;
						f4 = f3 * tran_y_delta;
						v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(0, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(0, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(0, 3) * f4;
						v2 = bic_cur[temp_var_ind].InterpCoef_mat(1, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(1, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(1, 3) * f4;
						v3 = bic_cur[temp_var_ind].InterpCoef_mat(2, 0) + bic_cur[temp_var_ind].InterpCoef_mat(2, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(2, 3) * f4;
						v4 = bic_cur[temp_var_ind].InterpCoef_mat(3, 0) + bic_cur[temp_var_ind].InterpCoef_mat(3, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(3, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 3) * f4;

						vl_now = v4;
						vl_now = vl_now * tran_x_delta + v3;
						vl_now = vl_now * tran_x_delta + v2;
						vl_now = vl_now * tran_x_delta + v1;
						float  norm_diff = (Img_ref[pp + qq * hei] - hess_ref[tid_self].mean_val) * hess_ref[tid_self].dev_val
							- (vl_now - mean_value) * dev_value;
						grad_cof[0] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0);
						grad_cof[1] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1);
						grad_cof[2] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0) * delta_x;
						grad_cof[3] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0) * delta_y;
						grad_cof[4] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1) * delta_x;
						grad_cof[5] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1) * delta_y;
						params[8] += powf(norm_diff, 2);
					}
				}
				for (int ss = 0; ss < 6; ss++)
				{
					grad_cof[ss] = -2.0 * grad_cof[ss] * hess_ref[tid_self].dev_val;
				}
				params_temp[0] = grad_cof[0];
				params_temp[1] = grad_cof[1] - L21 * params_temp[0];
				params_temp[2] = grad_cof[2] - L31 * params_temp[0] - L32 * params_temp[1];
				params_temp[3] = grad_cof[3] - L41 * params_temp[0] - L42 * params_temp[1] - L43 * params_temp[2];
				params_temp[4] = grad_cof[4] - L51 * params_temp[0] - L52 * params_temp[1] - L53 * params_temp[2] - L54 * params_temp[3];
				params_temp[5] = grad_cof[5] - L61 * params_temp[0] - L62 * params_temp[1] - L63 * params_temp[2] - L64 * params_temp[3] - L65 * params_temp[4];
				delta_params[5] = params_temp[5] / D66;
				delta_params[4] = params_temp[4] / D55 - L65 * delta_params[5];
				delta_params[3] = params_temp[3] / D44 - L54 * delta_params[4] - L64 * delta_params[5];
				delta_params[2] = params_temp[2] / D33 - L43 * delta_params[3] - L53 * delta_params[4] - L63 * delta_params[5];
				delta_params[1] = params_temp[1] / D22 - L32 * delta_params[2] - L42 * delta_params[3] - L52 * delta_params[4] - L62 * delta_params[5];
				delta_params[0] = params_temp[0] / D11 - L21 * delta_params[1] - L31 * delta_params[2] - L41 * delta_params[3] - L51 * delta_params[4] - L61 * delta_params[5];


				params[9] = sqrtf(delta_params[0] * delta_params[0] + delta_params[1] * delta_params[1] + delta_params[2] * delta_params[2]
					+ delta_params[3] * delta_params[3] + delta_params[4] * delta_params[4] + delta_params[5] * delta_params[5]);
				denominator = delta_params[5] + delta_params[2] + delta_params[5] * delta_params[2] - delta_params[4] * delta_params[3] + 1;

				if (denominator == 0)
				{
					Result[tid_self].error_type = DIC_failed_type::Gradient_explosion;
					return;
				}
				add_v = params[2];
				add_u = params[3];
				add_dvp1 = params[4];
				add_dvp2 = params[5];
				add_dup1 = params[6];
				add_dup2 = params[7];

				params[2] = add_v - ((add_dvp1 + 1) * (delta_params[0] * (1 + delta_params[5]) - delta_params[1] * delta_params[3]) +
					add_dvp2 * (delta_params[1] * (1 + delta_params[2]) - delta_params[0] * delta_params[4])) / denominator;
				params[3] = add_u - ((add_dup2 + 1) * (delta_params[1] * (1 + delta_params[2]) - delta_params[0] * delta_params[4]) +
					add_dup1 * (delta_params[0] * (1 + delta_params[5]) - delta_params[1] * delta_params[3])) / denominator;
				params[4] = ((delta_params[5] + 1) * (add_dvp1 + 1) - delta_params[4] * add_dvp2) / denominator - 1;
				params[5] = (add_dvp2 * (delta_params[2] + 1) - delta_params[3] * (add_dvp1 + 1)) / denominator;
				params[6] = (add_dup1 * (delta_params[5] + 1) - delta_params[4] * (add_dup2 + 1)) / denominator;
				params[7] = ((delta_params[2] + 1) * (add_dup2 + 1) - delta_params[3] * add_dup1) / denominator - 1;
			}
		}
		break;
		default:
		{
			while ((iter_now++) < max_iter && params[9] > stop_g && success)
			{
				mean_value = 0;
				dev_value = 0;
				Num_weight = 0;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						if (((pp - ii) * (pp - ii) + (qq - jj) * (qq - jj)) <= dual_R)
						{
							tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
							tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

							tran_x_floor = floor(tran_x);
							tran_y_floor = floor(tran_y);
							if (tran_x_floor < 0 || tran_y_floor < 0 ||
								tran_x_floor >= hei || tran_y_floor >= wid)
							{
								Result[tid_self].error_type = DIC_failed_type::Out_of_borded;
								return;
							}
							tran_x_delta = tran_x - (float)tran_x_floor;
							tran_y_delta = tran_y - (float)tran_y_floor;
							temp_var_ind = tran_x_floor * wid + tran_y_floor;
							if (!bic_cur[temp_var_ind].valid)
							{
								Result[tid_self].error_type = DIC_failed_type::Out_of_borded;
								return;
							}
							f2 = tran_y_delta;
							f3 = f2 * tran_y_delta;
							f4 = f3 * tran_y_delta;
							v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(0, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(0, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(0, 3) * f4;
							v2 = bic_cur[temp_var_ind].InterpCoef_mat(1, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(1, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(1, 3) * f4;
							v3 = bic_cur[temp_var_ind].InterpCoef_mat(2, 0) + bic_cur[temp_var_ind].InterpCoef_mat(2, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(2, 3) * f4;
							v4 = bic_cur[temp_var_ind].InterpCoef_mat(3, 0) + bic_cur[temp_var_ind].InterpCoef_mat(3, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(3, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 3) * f4;

							vl_now = v4;
							vl_now = vl_now * tran_x_delta + v3;
							vl_now = vl_now * tran_x_delta + v2;
							vl_now = vl_now * tran_x_delta + v1;
							mean_value += vl_now;
							Num_weight = Num_weight + 1;
						}
					}
				}
				Num_weight_global = Num_weight;
				mean_value /= Num_weight;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						if (((pp - ii) * (pp - ii) + (qq - jj) * (qq - jj)) <= dual_R)
						{
							tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
							tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

							tran_x_floor = floor(tran_x);
							tran_y_floor = floor(tran_y);
							tran_x_delta = tran_x - (float)tran_x_floor;
							tran_y_delta = tran_y - (float)tran_y_floor;
							temp_var_ind = tran_x_floor * wid + tran_y_floor;
							f2 = tran_y_delta;
							f3 = f2 * tran_y_delta;
							f4 = f3 * tran_y_delta;
							v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(0, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(0, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(0, 3) * f4;
							v2 = bic_cur[temp_var_ind].InterpCoef_mat(1, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(1, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(1, 3) * f4;
							v3 = bic_cur[temp_var_ind].InterpCoef_mat(2, 0) + bic_cur[temp_var_ind].InterpCoef_mat(2, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(2, 3) * f4;
							v4 = bic_cur[temp_var_ind].InterpCoef_mat(3, 0) + bic_cur[temp_var_ind].InterpCoef_mat(3, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(3, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 3) * f4;

							vl_now = v4;
							vl_now = vl_now * tran_x_delta + v3;
							vl_now = vl_now * tran_x_delta + v2;
							vl_now = vl_now * tran_x_delta + v1;
							dev_value += powf(vl_now - mean_value, 2);

						}
					}
				}
				dev_value = sqrt(dev_value);
				if (dev_value > 0)
				{
					dev_value = 1 / dev_value;
				}
				else
				{
					Result[tid_self].error_type = DIC_failed_type::No_texture;
					return;
				}
				float grad_cof[6];
				grad_cof[0] = 0;
				grad_cof[1] = 0;
				grad_cof[2] = 0;
				grad_cof[3] = 0;
				grad_cof[4] = 0;
				grad_cof[5] = 0;
				params[8] = 0;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						if (((pp - ii) * (pp - ii) + (qq - jj) * (qq - jj)) <= dual_R)
						{
							tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
							tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

							tran_x_floor = floor(tran_x);
							tran_y_floor = floor(tran_y);
							tran_x_delta = tran_x - (float)tran_x_floor;
							tran_y_delta = tran_y - (float)tran_y_floor;
							temp_var_ind = tran_x_floor * wid + tran_y_floor;
							f2 = tran_y_delta;
							f3 = f2 * tran_y_delta;
							f4 = f3 * tran_y_delta;
							v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(0, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(0, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(0, 3) * f4;
							v2 = bic_cur[temp_var_ind].InterpCoef_mat(1, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(1, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(1, 3) * f4;
							v3 = bic_cur[temp_var_ind].InterpCoef_mat(2, 0) + bic_cur[temp_var_ind].InterpCoef_mat(2, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(2, 3) * f4;
							v4 = bic_cur[temp_var_ind].InterpCoef_mat(3, 0) + bic_cur[temp_var_ind].InterpCoef_mat(3, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(3, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 3) * f4;

							vl_now = v4;
							vl_now = vl_now * tran_x_delta + v3;
							vl_now = vl_now * tran_x_delta + v2;
							vl_now = vl_now * tran_x_delta + v1;
							float  norm_diff = (Img_ref[pp + qq * hei] - hess_ref[tid_self].mean_val) * hess_ref[tid_self].dev_val
								- (vl_now - mean_value) * dev_value;
							grad_cof[0] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0);
							grad_cof[1] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1);
							grad_cof[2] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0) * delta_x;
							grad_cof[3] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0) * delta_y;
							grad_cof[4] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1) * delta_x;
							grad_cof[5] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1) * delta_y;
							params[8] += powf(norm_diff, 2);
						}
					}
				}
				for (int ss = 0; ss < 6; ss++)
				{
					grad_cof[ss] = -2.0 * grad_cof[ss] * hess_ref[tid_self].dev_val;
				}
				params_temp[0] = grad_cof[0];
				params_temp[1] = grad_cof[1] - L21 * params_temp[0];
				params_temp[2] = grad_cof[2] - L31 * params_temp[0] - L32 * params_temp[1];
				params_temp[3] = grad_cof[3] - L41 * params_temp[0] - L42 * params_temp[1] - L43 * params_temp[2];
				params_temp[4] = grad_cof[4] - L51 * params_temp[0] - L52 * params_temp[1] - L53 * params_temp[2] - L54 * params_temp[3];
				params_temp[5] = grad_cof[5] - L61 * params_temp[0] - L62 * params_temp[1] - L63 * params_temp[2] - L64 * params_temp[3] - L65 * params_temp[4];
				delta_params[5] = params_temp[5] / D66;
				delta_params[4] = params_temp[4] / D55 - L65 * delta_params[5];
				delta_params[3] = params_temp[3] / D44 - L54 * delta_params[4] - L64 * delta_params[5];
				delta_params[2] = params_temp[2] / D33 - L43 * delta_params[3] - L53 * delta_params[4] - L63 * delta_params[5];
				delta_params[1] = params_temp[1] / D22 - L32 * delta_params[2] - L42 * delta_params[3] - L52 * delta_params[4] - L62 * delta_params[5];
				delta_params[0] = params_temp[0] / D11 - L21 * delta_params[1] - L31 * delta_params[2] - L41 * delta_params[3] - L51 * delta_params[4] - L61 * delta_params[5];

				params[9] = sqrtf(delta_params[0] * delta_params[0] + delta_params[1] * delta_params[1] + delta_params[2] * delta_params[2]
					+ delta_params[3] * delta_params[3] + delta_params[4] * delta_params[4] + delta_params[5] * delta_params[5]);
				denominator = delta_params[5] + delta_params[2] + delta_params[5] * delta_params[2] - delta_params[4] * delta_params[3] + 1;
				if (denominator == 0)
				{
					Result[tid_self].error_type = DIC_failed_type::Gradient_explosion;
					return;
				}
				add_v = params[2];
				add_u = params[3];
				add_dvp1 = params[4];
				add_dvp2 = params[5];
				add_dup1 = params[6];
				add_dup2 = params[7];

				params[2] = add_v - ((add_dvp1 + 1) * (delta_params[0] * (1 + delta_params[5]) - delta_params[1] * delta_params[3]) +
					add_dvp2 * (delta_params[1] * (1 + delta_params[2]) - delta_params[0] * delta_params[4])) / denominator;
				params[3] = add_u - ((add_dup2 + 1) * (delta_params[1] * (1 + delta_params[2]) - delta_params[0] * delta_params[4]) +
					add_dup1 * (delta_params[0] * (1 + delta_params[5]) - delta_params[1] * delta_params[3])) / denominator;
				params[4] = ((delta_params[5] + 1) * (add_dvp1 + 1) - delta_params[4] * add_dvp2) / denominator - 1;
				params[5] = (add_dvp2 * (delta_params[2] + 1) - delta_params[3] * (add_dvp1 + 1)) / denominator;
				params[6] = (add_dup1 * (delta_params[5] + 1) - delta_params[4] * (add_dup2 + 1)) / denominator;
				params[7] = ((delta_params[2] + 1) * (add_dup2 + 1) - delta_params[3] * add_dup1) / denominator - 1;
			}
		}
		break;
		}
	}
		break;
	default:
	{
		switch (cross)
		{
		case Square_type:
		{
			while ((iter_now++) < max_iter && params[9] > stop_g && success)
			{
				mean_value = 0;
				dev_value = 0;
				Num_weight = 0;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
						tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

						tran_x_floor = floor(tran_x);
						tran_y_floor = floor(tran_y);
						if (tran_x_floor < 0 || tran_y_floor < 0 ||
							tran_x_floor >= hei || tran_y_floor >= wid)
						{
							Result[tid_self].error_type = DIC_failed_type::Out_of_borded;
							return;
						}
						tran_x_delta = tran_x - (float)tran_x_floor;
						tran_y_delta = tran_y - (float)tran_y_floor;
						temp_var_ind = tran_x_floor * wid + tran_y_floor;
						if (!bic_cur[temp_var_ind].valid)
						{
							Result[tid_self].error_type = DIC_failed_type::Out_of_borded;
							return;
						}
						f2 = tran_x_delta;
						f3 = f2 * tran_x_delta;
						f4 = f3 * tran_x_delta;
						f5 = f4 * tran_x_delta;
						f6 = f5 * tran_x_delta;
						v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 0) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 0) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 0) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 0) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 0) * f6;
						v2 = bic_cur[temp_var_ind].InterpCoef_mat(0, 1) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 1) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 1) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 1) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 1) * f6;
						v3 = bic_cur[temp_var_ind].InterpCoef_mat(0, 2) + bic_cur[temp_var_ind].InterpCoef_mat(1, 2) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 2) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 2) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 2) * f6;
						v4 = bic_cur[temp_var_ind].InterpCoef_mat(0, 3) + bic_cur[temp_var_ind].InterpCoef_mat(1, 3) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 3) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 3) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 3) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 3) * f6;
						v5 = bic_cur[temp_var_ind].InterpCoef_mat(0, 4) + bic_cur[temp_var_ind].InterpCoef_mat(1, 4) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 4) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 4) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 4) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 4) * f6;
						v6 = bic_cur[temp_var_ind].InterpCoef_mat(0, 5) + bic_cur[temp_var_ind].InterpCoef_mat(1, 5) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 5) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 5) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 5) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 5) * f6;
						vl_now = v6;
						vl_now = vl_now * tran_y_delta + v5;
						vl_now = vl_now * tran_y_delta + v4;
						vl_now = vl_now * tran_y_delta + v3;
						vl_now = vl_now * tran_y_delta + v2;
						vl_now = vl_now * tran_y_delta + v1;
						mean_value += vl_now;

						Num_weight = Num_weight + 1;
					}
				}
				Num_weight_global = Num_weight;
				mean_value /= Num_weight;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
						tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

						tran_x_floor = floor(tran_x);
						tran_y_floor = floor(tran_y);
						tran_x_delta = tran_x - (float)tran_x_floor;
						tran_y_delta = tran_y - (float)tran_y_floor;
						temp_var_ind = tran_x_floor * wid + tran_y_floor;
						f2 = tran_x_delta;
						f3 = f2 * tran_x_delta;
						f4 = f3 * tran_x_delta;
						f5 = f4 * tran_x_delta;
						f6 = f5 * tran_x_delta;
						v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 0) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 0) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 0) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 0) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 0) * f6;
						v2 = bic_cur[temp_var_ind].InterpCoef_mat(0, 1) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 1) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 1) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 1) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 1) * f6;
						v3 = bic_cur[temp_var_ind].InterpCoef_mat(0, 2) + bic_cur[temp_var_ind].InterpCoef_mat(1, 2) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 2) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 2) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 2) * f6;
						v4 = bic_cur[temp_var_ind].InterpCoef_mat(0, 3) + bic_cur[temp_var_ind].InterpCoef_mat(1, 3) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 3) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 3) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 3) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 3) * f6;
						v5 = bic_cur[temp_var_ind].InterpCoef_mat(0, 4) + bic_cur[temp_var_ind].InterpCoef_mat(1, 4) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 4) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 4) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 4) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 4) * f6;
						v6 = bic_cur[temp_var_ind].InterpCoef_mat(0, 5) + bic_cur[temp_var_ind].InterpCoef_mat(1, 5) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 5) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 5) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 5) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 5) * f6;
						vl_now = v6;
						vl_now = vl_now * tran_y_delta + v5;
						vl_now = vl_now * tran_y_delta + v4;
						vl_now = vl_now * tran_y_delta + v3;
						vl_now = vl_now * tran_y_delta + v2;
						vl_now = vl_now * tran_y_delta + v1;
						dev_value += powf(vl_now - mean_value, 2);
					}
				}
				dev_value = sqrt(dev_value);
				if (dev_value > 0)
				{
					dev_value = 1 / dev_value;
				}
				else
				{
					Result[tid_self].error_type = DIC_failed_type::No_texture;
					return;
				}
				float grad_cof[6];
				grad_cof[0] = 0;
				grad_cof[1] = 0;
				grad_cof[2] = 0;
				grad_cof[3] = 0;
				grad_cof[4] = 0;
				grad_cof[5] = 0;
				params[8] = 0;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
						tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

						tran_x_floor = floor(tran_x);
						tran_y_floor = floor(tran_y);
						tran_x_delta = tran_x - (float)tran_x_floor;
						tran_y_delta = tran_y - (float)tran_y_floor;
						temp_var_ind = tran_x_floor * wid + tran_y_floor;
						f2 = tran_x_delta;
						f3 = f2 * tran_x_delta;
						f4 = f3 * tran_x_delta;
						f5 = f4 * tran_x_delta;
						f6 = f5 * tran_x_delta;
						v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 0) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 0) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 0) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 0) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 0) * f6;
						v2 = bic_cur[temp_var_ind].InterpCoef_mat(0, 1) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 1) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 1) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 1) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 1) * f6;
						v3 = bic_cur[temp_var_ind].InterpCoef_mat(0, 2) + bic_cur[temp_var_ind].InterpCoef_mat(1, 2) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 2) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 2) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 2) * f6;
						v4 = bic_cur[temp_var_ind].InterpCoef_mat(0, 3) + bic_cur[temp_var_ind].InterpCoef_mat(1, 3) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 3) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 3) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 3) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 3) * f6;
						v5 = bic_cur[temp_var_ind].InterpCoef_mat(0, 4) + bic_cur[temp_var_ind].InterpCoef_mat(1, 4) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 4) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 4) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 4) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 4) * f6;
						v6 = bic_cur[temp_var_ind].InterpCoef_mat(0, 5) + bic_cur[temp_var_ind].InterpCoef_mat(1, 5) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 5) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 5) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 5) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 5) * f6;
						vl_now = v6;
						vl_now = vl_now * tran_y_delta + v5;
						vl_now = vl_now * tran_y_delta + v4;
						vl_now = vl_now * tran_y_delta + v3;
						vl_now = vl_now * tran_y_delta + v2;
						vl_now = vl_now * tran_y_delta + v1;
						float  norm_diff = (Img_ref[pp + qq * hei] - hess_ref[tid_self].mean_val) * hess_ref[tid_self].dev_val
							- (vl_now - mean_value) * dev_value;

						grad_cof[0] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0);
						grad_cof[1] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1);
						grad_cof[2] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0) * delta_x;
						grad_cof[3] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0) * delta_y;
						grad_cof[4] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1) * delta_x;
						grad_cof[5] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1) * delta_y;
						params[8] += powf(norm_diff, 2);
					}
				}
				for (int ss = 0; ss < 6; ss++)
				{
					grad_cof[ss] = -2.0 * grad_cof[ss] * hess_ref[tid_self].dev_val;
				}
				params_temp[0] = grad_cof[0];
				params_temp[1] = grad_cof[1] - L21 * params_temp[0];
				params_temp[2] = grad_cof[2] - L31 * params_temp[0] - L32 * params_temp[1];
				params_temp[3] = grad_cof[3] - L41 * params_temp[0] - L42 * params_temp[1] - L43 * params_temp[2];
				params_temp[4] = grad_cof[4] - L51 * params_temp[0] - L52 * params_temp[1] - L53 * params_temp[2] - L54 * params_temp[3];
				params_temp[5] = grad_cof[5] - L61 * params_temp[0] - L62 * params_temp[1] - L63 * params_temp[2] - L64 * params_temp[3] - L65 * params_temp[4];
				delta_params[5] = params_temp[5] / D66;
				delta_params[4] = params_temp[4] / D55 - L65 * delta_params[5];
				delta_params[3] = params_temp[3] / D44 - L54 * delta_params[4] - L64 * delta_params[5];
				delta_params[2] = params_temp[2] / D33 - L43 * delta_params[3] - L53 * delta_params[4] - L63 * delta_params[5];
				delta_params[1] = params_temp[1] / D22 - L32 * delta_params[2] - L42 * delta_params[3] - L52 * delta_params[4] - L62 * delta_params[5];
				delta_params[0] = params_temp[0] / D11 - L21 * delta_params[1] - L31 * delta_params[2] - L41 * delta_params[3] - L51 * delta_params[4] - L61 * delta_params[5];

				params[9] = sqrtf(delta_params[0] * delta_params[0] + delta_params[1] * delta_params[1] + delta_params[2] * delta_params[2]
					+ delta_params[3] * delta_params[3] + delta_params[4] * delta_params[4] + delta_params[5] * delta_params[5]);
				denominator = delta_params[5] + delta_params[2] + delta_params[5] * delta_params[2] - delta_params[4] * delta_params[3] + 1;
				if (denominator == 0)
				{
					Result[tid_self].error_type = DIC_failed_type::Gradient_explosion;
					return;
				}
				add_v = params[2];
				add_u = params[3];
				add_dvp1 = params[4];
				add_dvp2 = params[5];
				add_dup1 = params[6];
				add_dup2 = params[7];

				params[2] = add_v - ((add_dvp1 + 1) * (delta_params[0] * (1 + delta_params[5]) - delta_params[1] * delta_params[3]) +
					add_dvp2 * (delta_params[1] * (1 + delta_params[2]) - delta_params[0] * delta_params[4])) / denominator;
				params[3] = add_u - ((add_dup2 + 1) * (delta_params[1] * (1 + delta_params[2]) - delta_params[0] * delta_params[4]) +
					add_dup1 * (delta_params[0] * (1 + delta_params[5]) - delta_params[1] * delta_params[3])) / denominator;
				params[4] = ((delta_params[5] + 1) * (add_dvp1 + 1) - delta_params[4] * add_dvp2) / denominator - 1;
				params[5] = (add_dvp2 * (delta_params[2] + 1) - delta_params[3] * (add_dvp1 + 1)) / denominator;
				params[6] = (add_dup1 * (delta_params[5] + 1) - delta_params[4] * (add_dup2 + 1)) / denominator;
				params[7] = ((delta_params[2] + 1) * (add_dup2 + 1) - delta_params[3] * add_dup1) / denominator - 1;
			}
		}
		break;
		default:
		{
			while ((iter_now++) < max_iter && params[9] > stop_g && success)
			{
				mean_value = 0;
				dev_value = 0;
				Num_weight = 0;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						if (((pp - ii) * (pp - ii) + (qq - jj) * (qq - jj)) <= dual_R)
						{
							tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
							tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

							tran_x_floor = floor(tran_x);
							tran_y_floor = floor(tran_y);
							if (tran_x_floor < 0 || tran_y_floor < 0 ||
								tran_x_floor >= hei || tran_y_floor >= wid)
							{
								Result[tid_self].error_type = DIC_failed_type::Out_of_borded;
								return;
							}
							tran_x_delta = tran_x - (float)tran_x_floor;
							tran_y_delta = tran_y - (float)tran_y_floor;
							temp_var_ind = tran_x_floor * wid + tran_y_floor;
							if (!bic_cur[temp_var_ind].valid)
							{
								Result[tid_self].error_type = DIC_failed_type::Out_of_borded;
								return;
							}
							f2 = tran_x_delta;
							f3 = f2 * tran_x_delta;
							f4 = f3 * tran_x_delta;
							f5 = f4 * tran_x_delta;
							f6 = f5 * tran_x_delta;
							v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 0) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 0) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 0) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 0) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 0) * f6;
							v2 = bic_cur[temp_var_ind].InterpCoef_mat(0, 1) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 1) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 1) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 1) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 1) * f6;
							v3 = bic_cur[temp_var_ind].InterpCoef_mat(0, 2) + bic_cur[temp_var_ind].InterpCoef_mat(1, 2) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 2) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 2) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 2) * f6;
							v4 = bic_cur[temp_var_ind].InterpCoef_mat(0, 3) + bic_cur[temp_var_ind].InterpCoef_mat(1, 3) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 3) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 3) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 3) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 3) * f6;
							v5 = bic_cur[temp_var_ind].InterpCoef_mat(0, 4) + bic_cur[temp_var_ind].InterpCoef_mat(1, 4) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 4) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 4) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 4) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 4) * f6;
							v6 = bic_cur[temp_var_ind].InterpCoef_mat(0, 5) + bic_cur[temp_var_ind].InterpCoef_mat(1, 5) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 5) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 5) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 5) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 5) * f6;
							vl_now = v6;
							vl_now = vl_now * tran_y_delta + v5;
							vl_now = vl_now * tran_y_delta + v4;
							vl_now = vl_now * tran_y_delta + v3;
							vl_now = vl_now * tran_y_delta + v2;
							vl_now = vl_now * tran_y_delta + v1;
							mean_value += vl_now;
							Num_weight = Num_weight + 1;
						}
					}
				}
				Num_weight_global = Num_weight;
				mean_value /= Num_weight;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						if (((pp - ii) * (pp - ii) + (qq - jj) * (qq - jj)) <= dual_R)
						{
							tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
							tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

							tran_x_floor = floor(tran_x);
							tran_y_floor = floor(tran_y);
							tran_x_delta = tran_x - (float)tran_x_floor;
							tran_y_delta = tran_y - (float)tran_y_floor;
							temp_var_ind = tran_x_floor * wid + tran_y_floor;
							f2 = tran_x_delta;
							f3 = f2 * tran_x_delta;
							f4 = f3 * tran_x_delta;
							f5 = f4 * tran_x_delta;
							f6 = f5 * tran_x_delta;
							v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 0) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 0) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 0) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 0) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 0) * f6;
							v2 = bic_cur[temp_var_ind].InterpCoef_mat(0, 1) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 1) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 1) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 1) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 1) * f6;
							v3 = bic_cur[temp_var_ind].InterpCoef_mat(0, 2) + bic_cur[temp_var_ind].InterpCoef_mat(1, 2) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 2) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 2) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 2) * f6;
							v4 = bic_cur[temp_var_ind].InterpCoef_mat(0, 3) + bic_cur[temp_var_ind].InterpCoef_mat(1, 3) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 3) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 3) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 3) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 3) * f6;
							v5 = bic_cur[temp_var_ind].InterpCoef_mat(0, 4) + bic_cur[temp_var_ind].InterpCoef_mat(1, 4) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 4) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 4) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 4) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 4) * f6;
							v6 = bic_cur[temp_var_ind].InterpCoef_mat(0, 5) + bic_cur[temp_var_ind].InterpCoef_mat(1, 5) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 5) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 5) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 5) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 5) * f6;
							vl_now = v6;
							vl_now = vl_now * tran_y_delta + v5;
							vl_now = vl_now * tran_y_delta + v4;
							vl_now = vl_now * tran_y_delta + v3;
							vl_now = vl_now * tran_y_delta + v2;
							vl_now = vl_now * tran_y_delta + v1;
							dev_value += powf(vl_now - mean_value, 2);

						}
					}
				}
				dev_value = sqrt(dev_value);
				if (dev_value > 0)
				{
					dev_value = 1 / dev_value;
				}
				else
				{
					Result[tid_self].error_type = DIC_failed_type::No_texture;
					return;
				}
				float grad_cof[6];
				grad_cof[0] = 0;
				grad_cof[1] = 0;
				grad_cof[2] = 0;
				grad_cof[3] = 0;
				grad_cof[4] = 0;
				grad_cof[5] = 0;
				params[8] = 0;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						if (((pp - ii) * (pp - ii) + (qq - jj) * (qq - jj)) <= dual_R)
						{
							tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
							tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

							tran_x_floor = floor(tran_x);
							tran_y_floor = floor(tran_y);
							tran_x_delta = tran_x - (float)tran_x_floor;
							tran_y_delta = tran_y - (float)tran_y_floor;
							temp_var_ind = tran_x_floor * wid + tran_y_floor;
							f2 = tran_x_delta;
							f3 = f2 * tran_x_delta;
							f4 = f3 * tran_x_delta;
							f5 = f4 * tran_x_delta;
							f6 = f5 * tran_x_delta;
							v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 0) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 0) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 0) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 0) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 0) * f6;
							v2 = bic_cur[temp_var_ind].InterpCoef_mat(0, 1) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 1) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 1) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 1) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 1) * f6;
							v3 = bic_cur[temp_var_ind].InterpCoef_mat(0, 2) + bic_cur[temp_var_ind].InterpCoef_mat(1, 2) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 2) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 2) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 2) * f6;
							v4 = bic_cur[temp_var_ind].InterpCoef_mat(0, 3) + bic_cur[temp_var_ind].InterpCoef_mat(1, 3) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 3) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 3) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 3) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 3) * f6;
							v5 = bic_cur[temp_var_ind].InterpCoef_mat(0, 4) + bic_cur[temp_var_ind].InterpCoef_mat(1, 4) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 4) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 4) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 4) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 4) * f6;
							v6 = bic_cur[temp_var_ind].InterpCoef_mat(0, 5) + bic_cur[temp_var_ind].InterpCoef_mat(1, 5) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 5) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 5) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 5) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 5) * f6;
							vl_now = v6;
							vl_now = vl_now * tran_y_delta + v5;
							vl_now = vl_now * tran_y_delta + v4;
							vl_now = vl_now * tran_y_delta + v3;
							vl_now = vl_now * tran_y_delta + v2;
							vl_now = vl_now * tran_y_delta + v1;
							float  norm_diff = (Img_ref[pp + qq * hei] - hess_ref[tid_self].mean_val) * hess_ref[tid_self].dev_val
								- (vl_now - mean_value) * dev_value;
							grad_cof[0] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0);
							grad_cof[1] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1);
							grad_cof[2] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0) * delta_x;
							grad_cof[3] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0) * delta_y;
							grad_cof[4] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1) * delta_x;
							grad_cof[5] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1) * delta_y;
							params[8] += powf(norm_diff, 2);
						}
					}
				}
				for (int ss = 0; ss < 6; ss++)
				{
					grad_cof[ss] = -2.0 * grad_cof[ss] * hess_ref[tid_self].dev_val;
				}
				params_temp[0] = grad_cof[0];
				params_temp[1] = grad_cof[1] - L21 * params_temp[0];
				params_temp[2] = grad_cof[2] - L31 * params_temp[0] - L32 * params_temp[1];
				params_temp[3] = grad_cof[3] - L41 * params_temp[0] - L42 * params_temp[1] - L43 * params_temp[2];
				params_temp[4] = grad_cof[4] - L51 * params_temp[0] - L52 * params_temp[1] - L53 * params_temp[2] - L54 * params_temp[3];
				params_temp[5] = grad_cof[5] - L61 * params_temp[0] - L62 * params_temp[1] - L63 * params_temp[2] - L64 * params_temp[3] - L65 * params_temp[4];
				delta_params[5] = params_temp[5] / D66;
				delta_params[4] = params_temp[4] / D55 - L65 * delta_params[5];
				delta_params[3] = params_temp[3] / D44 - L54 * delta_params[4] - L64 * delta_params[5];
				delta_params[2] = params_temp[2] / D33 - L43 * delta_params[3] - L53 * delta_params[4] - L63 * delta_params[5];
				delta_params[1] = params_temp[1] / D22 - L32 * delta_params[2] - L42 * delta_params[3] - L52 * delta_params[4] - L62 * delta_params[5];
				delta_params[0] = params_temp[0] / D11 - L21 * delta_params[1] - L31 * delta_params[2] - L41 * delta_params[3] - L51 * delta_params[4] - L61 * delta_params[5];


				params[9] = sqrtf(delta_params[0] * delta_params[0] + delta_params[1] * delta_params[1] + delta_params[2] * delta_params[2]
					+ delta_params[3] * delta_params[3] + delta_params[4] * delta_params[4] + delta_params[5] * delta_params[5]);
				denominator = delta_params[5] + delta_params[2] + delta_params[5] * delta_params[2] - delta_params[4] * delta_params[3] + 1;
				if (denominator == 0)
				{
					Result[tid_self].error_type = DIC_failed_type::Gradient_explosion;
					return;
				}
				add_v = params[2];
				add_u = params[3];
				add_dvp1 = params[4];
				add_dvp2 = params[5];
				add_dup1 = params[6];
				add_dup2 = params[7];

				params[2] = add_v - ((add_dvp1 + 1) * (delta_params[0] * (1 + delta_params[5]) - delta_params[1] * delta_params[3]) +
					add_dvp2 * (delta_params[1] * (1 + delta_params[2]) - delta_params[0] * delta_params[4])) / denominator;
				params[3] = add_u - ((add_dup2 + 1) * (delta_params[1] * (1 + delta_params[2]) - delta_params[0] * delta_params[4]) +
					add_dup1 * (delta_params[0] * (1 + delta_params[5]) - delta_params[1] * delta_params[3])) / denominator;
				params[4] = ((delta_params[5] + 1) * (add_dvp1 + 1) - delta_params[4] * add_dvp2) / denominator - 1;
				params[5] = (add_dvp2 * (delta_params[2] + 1) - delta_params[3] * (add_dvp1 + 1)) / denominator;
				params[6] = (add_dup1 * (delta_params[5] + 1) - delta_params[4] * (add_dup2 + 1)) / denominator;
				params[7] = ((delta_params[2] + 1) * (add_dup2 + 1) - delta_params[3] * add_dup1) / denominator - 1;
			}
		}
		break;
		}
	}
		break;
	}

	if (params[8]!=0 && sqrt(params[8] / Num_weight_global) < Min_error)
	{
		Result[tid_self].valid = true;
		Result[tid_self].Cur_pixel.x = ii + params[2];
		Result[tid_self].Cur_pixel.y = jj + params[3];
		Result[tid_self].Displace_pixel.x = params[2];
		Result[tid_self].Displace_pixel.y = params[3];
		Result[tid_self].dudp1 = params[4];
		Result[tid_self].dudp2 = params[5];
		Result[tid_self].dvdp1 = params[6];
		Result[tid_self].dvdp2 = params[7];
		Result[tid_self].C_LS = params[8];
		Result[tid_self].grad = params[9];
		Result[tid_self].C_LS_ABS = sqrt(params[8] / Num_weight_global);
		Result[tid_self].iter = iter_now;
		return;
	}
}


__global__ void Get_icgn_float_backtrack(float* Img_ref, float* Img_cur, Hess_struct* hess_ref, InterpCoef_struct* bic_ref, InterpCoef_struct* bic_cur,
	DIC_Result_2D_struct* Result, int wid, int hei, int window_R, int search_R, float Min_corr, float Min_error, Mean_struct* Cur_Image_mean,
	float stop_g, int max_iter, Window_Cross_type cross, Interpolation_method interp)
{
	int tid = blockIdx.x * blockDim.x + threadIdx.x;
	int jj = tid / (hei);
	int ii = tid % (hei);

	if ((jj < 0) || (ii < 0) || (jj >= ((wid))) || (ii >= ((hei))))
	{
		return;
	}
	int tid_self = ii * wid + jj;

	if ((jj < window_R) || (ii < window_R) || (jj >= ((wid)-window_R)) || (ii >= ((hei)-window_R)))
	{
		return;
	}
	if (!Result[tid_self].valid_first)
	{
		return;
	}
	if (Result[tid_self].valid)
	{
		return;
	}
	if (!hess_ref[tid_self].valid)
	{
		return;
	}
	Result[tid_self].valid = false;
	float f2, f3, f4, f5, f6;
	float v1, v2, v3, v4, v5, v6;
	float G21, G31, G32, G41, G42, G43, G51, G52, G53, G54, G61, G62, G63, G64, G65;
	float L21, L31, L32, L41, L42, L43, L51, L52, L53, L54, L61, L62, L63, L64, L65;
	float D11, D22, D33, D44, D55, D66;
	D11 = hess_ref[tid_self].Hess_mat(0, 0);
	G21 = hess_ref[tid_self].Hess_mat(1, 0);
	G31 = hess_ref[tid_self].Hess_mat(2, 0);
	G41 = hess_ref[tid_self].Hess_mat(3, 0);
	G51 = hess_ref[tid_self].Hess_mat(4, 0);
	G61 = hess_ref[tid_self].Hess_mat(5, 0);
	L21 = G21 / D11;
	L31 = G31 / D11;
	L41 = G41 / D11;
	L51 = G51 / D11;
	L61 = G61 / D11;
	D22 = hess_ref[tid_self].Hess_mat(1, 1) - L21 * G21;
	G32 = hess_ref[tid_self].Hess_mat(2, 1) - G31 * L21;
	G42 = hess_ref[tid_self].Hess_mat(3, 1) - G41 * L21;
	G52 = hess_ref[tid_self].Hess_mat(4, 1) - G51 * L21;
	G62 = hess_ref[tid_self].Hess_mat(5, 1) - G61 * L21;
	L32 = G32 / D22;
	L42 = G42 / D22;
	L52 = G52 / D22;
	L62 = G62 / D22;
	D33 = hess_ref[tid_self].Hess_mat(2, 2) - L31 * G31 - L32 * G32;
	G43 = hess_ref[tid_self].Hess_mat(3, 2) - G41 * L31 - G42 * L32;
	G53 = hess_ref[tid_self].Hess_mat(4, 2) - G51 * L31 - G52 * L32;
	G63 = hess_ref[tid_self].Hess_mat(5, 2) - G61 * L31 - G62 * L32;
	L43 = G43 / D33;
	L53 = G53 / D33;
	L63 = G63 / D33;
	D44 = hess_ref[tid_self].Hess_mat(3, 3) - L41 * G41 - L42 * G42 - L43 * G43;
	G54 = hess_ref[tid_self].Hess_mat(4, 3) - G51 * L41 - G52 * L42 - G53 * L43;
	G64 = hess_ref[tid_self].Hess_mat(5, 3) - G61 * L41 - G62 * L42 - G63 * L43;
	L54 = G54 / D44;
	L64 = G64 / D44;
	D55 = hess_ref[tid_self].Hess_mat(4, 4) - L51 * G51 - L52 * G52 - L53 * G53 - L54 * G54;
	G65 = hess_ref[tid_self].Hess_mat(5, 4) - G61 * L51 - G62 * L52 - G63 * L53 - G64 * L54;
	L65 = G65 / D55;
	D66 = hess_ref[tid_self].Hess_mat(5, 5) - L61 * G61 - L62 * G62 - L63 * G63 - L64 * G64 - L65 * G65;
	int dual_R = window_R * window_R;
	int iter_now = 0;
	bool success = true;
	float Num_weight_global = 0;
	float vl_now;
	int temp_var_ind;
	float params_temp[6];
	float delta_params[6];
	float add_v, add_u, add_dvp1, add_dvp2, add_dup1, add_dup2;
	float denominator;
	float delta_x, delta_y;
	float tran_x, tran_y;
	int tran_x_floor, tran_y_floor;
	float tran_x_delta, tran_y_delta;
	float mean_value = 0;
	float dev_value = 0;
	float Num_weight = 0;


	int ii_new = ii + Result[tid_self].Displace_pixel.x;
	int jj_new = jj + Result[tid_self].Displace_pixel.y;
	int left_pixel = jj_new - search_R;
	int up_pixel = ii_new - search_R;
	int right_pixel = jj_new + search_R;
	int down_pixel = ii_new + search_R;
	left_pixel = left_pixel < window_R ? window_R : left_pixel;
	up_pixel = up_pixel < window_R ? window_R : up_pixel;
	right_pixel = right_pixel > (wid - 1 - window_R) ? (wid - 1 - window_R) : right_pixel;
	down_pixel = down_pixel > (hei - 1 - window_R) ? (hei - 1 - window_R) : down_pixel;
	float corr_max = 0;
	int pixel_x = 0;
	int pixel_y = 0;
	for (int pp = left_pixel; pp <= right_pixel; pp++)
	{
		for (int qq = up_pixel; qq <= down_pixel; qq++)
		{
			float sum_mm = 0, sum_c = 0, sum_r = 0;
			for (int tt = pp - window_R; tt <= pp + window_R; tt++)
			{
				for (int ss = qq - window_R; ss <= qq + window_R; ss++)
				{

					if (cross == Window_Cross_type::Circle_type)
					{
						if (((ss - qq) * (ss - qq) + (tt - pp) * (tt - pp)) <= dual_R)
						{
							float sub_ref = Img_ref[(ss - qq + ii_new) + (tt - pp + jj_new) * hei] - hess_ref[ii_new * wid + jj_new].mean_val;
							float sub_cur = Img_cur[ss + tt * hei] - Cur_Image_mean[qq * wid + pp].mean_val;
							sum_mm += sub_ref * sub_cur;
							sum_r += sub_ref * sub_ref;
							sum_c += sub_cur * sub_cur;
						}
					}
					if (cross == Window_Cross_type::Square_type)
					{
						float sub_ref = Img_ref[(ss - qq + ii_new) + (tt - pp + jj_new) * hei] - hess_ref[ii_new * wid + jj_new].mean_val;
						float sub_cur = Img_cur[ss + tt * hei] - Cur_Image_mean[qq * wid + pp].mean_val;
						sum_mm += sub_ref * sub_cur;
						sum_r += sub_ref * sub_ref;
						sum_c += sub_cur * sub_cur;
					}

				}
			}
			float corr_now = sum_mm / sqrt(sum_r * sum_c);
			if (corr_now > corr_max)
			{
				corr_max = corr_now;
				pixel_x = qq;
				pixel_y = pp;
			}
		}
	}
	if (corr_max < Min_corr)
	{
		return;
	}

	float params[10] = { ii, jj, (float)pixel_x - (float)ii, (float)pixel_y - (float)jj
							, Result[tid_self].dudp1, Result[tid_self].dudp2, Result[tid_self].dvdp1, Result[tid_self].dvdp2, 0, 1000 };
	switch (interp)
	{
	case Neareast_Interpolation:
	{
		switch (cross)
		{
		case Square_type:
		{
			while ((iter_now++) < max_iter && params[9] > stop_g && success)
			{
				mean_value = 0;
				dev_value = 0;
				Num_weight = 0;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
						tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;
						tran_x_floor = round(tran_x);
						tran_y_floor = round(tran_y);
						if (tran_x_floor < 0 || tran_y_floor < 0 ||
							tran_x_floor >= hei || tran_y_floor >= wid)
						{
							Result[tid_self].error_type = DIC_failed_type::Out_of_borded;
							return;
						}
						temp_var_ind = tran_x_floor + tran_y_floor * hei;
						vl_now = Img_cur[temp_var_ind];
						mean_value += vl_now;

						Num_weight = Num_weight + 1;
					}
				}
				Num_weight_global = Num_weight;
				mean_value /= Num_weight;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
						tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;
						tran_x_floor = round(tran_x);
						tran_y_floor = round(tran_y);
						temp_var_ind = tran_x_floor + tran_y_floor * hei;
						vl_now = Img_cur[temp_var_ind];
						dev_value += powf(vl_now - mean_value, 2);
					}
				}
				dev_value = sqrt(dev_value);
				if (dev_value > 0)
				{
					dev_value = 1 / dev_value;
				}
				else
				{
					Result[tid_self].error_type = DIC_failed_type::No_texture;
					return;
				}
				float grad_cof[6];
				grad_cof[0] = 0;
				grad_cof[1] = 0;
				grad_cof[2] = 0;
				grad_cof[3] = 0;
				grad_cof[4] = 0;
				grad_cof[5] = 0;
				params[8] = 0;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
						tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

						tran_x_floor = round(tran_x);
						tran_y_floor = round(tran_y);
						temp_var_ind = tran_x_floor + tran_y_floor * hei;
						vl_now = Img_cur[temp_var_ind];
						float  norm_diff = (Img_ref[pp + qq * hei] - hess_ref[tid_self].mean_val) * hess_ref[tid_self].dev_val
							- (vl_now - mean_value) * dev_value;

						grad_cof[0] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0);
						grad_cof[1] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1);
						grad_cof[2] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0) * delta_x;
						grad_cof[3] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0) * delta_y;
						grad_cof[4] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1) * delta_x;
						grad_cof[5] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1) * delta_y;
						params[8] += powf(norm_diff, 2);
					}
				}
				for (int ss = 0; ss < 6; ss++)
				{
					grad_cof[ss] = -2.0 * grad_cof[ss] * hess_ref[tid_self].dev_val;
				}
				params_temp[0] = grad_cof[0];
				params_temp[1] = grad_cof[1] - L21 * params_temp[0];
				params_temp[2] = grad_cof[2] - L31 * params_temp[0] - L32 * params_temp[1];
				params_temp[3] = grad_cof[3] - L41 * params_temp[0] - L42 * params_temp[1] - L43 * params_temp[2];
				params_temp[4] = grad_cof[4] - L51 * params_temp[0] - L52 * params_temp[1] - L53 * params_temp[2] - L54 * params_temp[3];
				params_temp[5] = grad_cof[5] - L61 * params_temp[0] - L62 * params_temp[1] - L63 * params_temp[2] - L64 * params_temp[3] - L65 * params_temp[4];
				delta_params[5] = params_temp[5] / D66;
				delta_params[4] = params_temp[4] / D55 - L65 * delta_params[5];
				delta_params[3] = params_temp[3] / D44 - L54 * delta_params[4] - L64 * delta_params[5];
				delta_params[2] = params_temp[2] / D33 - L43 * delta_params[3] - L53 * delta_params[4] - L63 * delta_params[5];
				delta_params[1] = params_temp[1] / D22 - L32 * delta_params[2] - L42 * delta_params[3] - L52 * delta_params[4] - L62 * delta_params[5];
				delta_params[0] = params_temp[0] / D11 - L21 * delta_params[1] - L31 * delta_params[2] - L41 * delta_params[3] - L51 * delta_params[4] - L61 * delta_params[5];

				params[9] = sqrtf(delta_params[0] * delta_params[0] + delta_params[1] * delta_params[1] + delta_params[2] * delta_params[2]
					+ delta_params[3] * delta_params[3] + delta_params[4] * delta_params[4] + delta_params[5] * delta_params[5]);
				denominator = delta_params[5] + delta_params[2] + delta_params[5] * delta_params[2] - delta_params[4] * delta_params[3] + 1;
				if (denominator == 0)
				{
					Result[tid_self].error_type = DIC_failed_type::No_texture;
					return;
				}
				add_v = params[2];
				add_u = params[3];
				add_dvp1 = params[4];
				add_dvp2 = params[5];
				add_dup1 = params[6];
				add_dup2 = params[7];

				params[2] = add_v - ((add_dvp1 + 1) * (delta_params[0] * (1 + delta_params[5]) - delta_params[1] * delta_params[3]) +
					add_dvp2 * (delta_params[1] * (1 + delta_params[2]) - delta_params[0] * delta_params[4])) / denominator;
				params[3] = add_u - ((add_dup2 + 1) * (delta_params[1] * (1 + delta_params[2]) - delta_params[0] * delta_params[4]) +
					add_dup1 * (delta_params[0] * (1 + delta_params[5]) - delta_params[1] * delta_params[3])) / denominator;
				params[4] = ((delta_params[5] + 1) * (add_dvp1 + 1) - delta_params[4] * add_dvp2) / denominator - 1;
				params[5] = (add_dvp2 * (delta_params[2] + 1) - delta_params[3] * (add_dvp1 + 1)) / denominator;
				params[6] = (add_dup1 * (delta_params[5] + 1) - delta_params[4] * (add_dup2 + 1)) / denominator;
				params[7] = ((delta_params[2] + 1) * (add_dup2 + 1) - delta_params[3] * add_dup1) / denominator - 1;
			}
		}
		break;
		default:
		{
			while ((iter_now++) < max_iter && params[9] > stop_g && success)
			{
				mean_value = 0;
				dev_value = 0;
				Num_weight = 0;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						if (((pp - ii) * (pp - ii) + (qq - jj) * (qq - jj)) <= dual_R)
						{
							delta_x = pp - ii;
							delta_y = qq - jj;
							tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
							tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;
							tran_x_floor = round(tran_x);
							tran_y_floor = round(tran_y);
							if (tran_x_floor < 0 || tran_y_floor < 0 ||
								tran_x_floor >= hei || tran_y_floor >= wid)
							{
								Result[tid_self].error_type = DIC_failed_type::Out_of_borded;
								return;
							}
							temp_var_ind = tran_x_floor + tran_y_floor * hei;
							vl_now = Img_cur[temp_var_ind];
							mean_value += vl_now;
							Num_weight = Num_weight + 1;
						}
					}
				}
				Num_weight_global = Num_weight;
				mean_value /= Num_weight;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						if (((pp - ii) * (pp - ii) + (qq - jj) * (qq - jj)) <= dual_R)
						{
							delta_x = pp - ii;
							delta_y = qq - jj;
							tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
							tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

							tran_x_floor = round(tran_x);
							tran_y_floor = round(tran_y);
							temp_var_ind = tran_x_floor + tran_y_floor * hei;
							vl_now = Img_cur[temp_var_ind];
							dev_value += powf(vl_now - mean_value, 2);
						}
					}
				}
				dev_value = sqrt(dev_value);
				if (dev_value > 0)
				{
					dev_value = 1 / dev_value;
				}
				else
				{
					Result[tid_self].error_type = DIC_failed_type::No_texture;
					return;
				}
				float grad_cof[6];
				grad_cof[0] = 0;
				grad_cof[1] = 0;
				grad_cof[2] = 0;
				grad_cof[3] = 0;
				grad_cof[4] = 0;
				grad_cof[5] = 0;
				params[8] = 0;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						if (((pp - ii) * (pp - ii) + (qq - jj) * (qq - jj)) <= dual_R)
						{
							delta_x = pp - ii;
							delta_y = qq - jj;
							tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
							tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

							tran_x_floor = round(tran_x);
							tran_y_floor = round(tran_y);
							temp_var_ind = tran_x_floor + tran_y_floor * hei;
							vl_now = Img_cur[temp_var_ind];
							float  norm_diff = (Img_ref[pp + qq * hei] - hess_ref[tid_self].mean_val) * hess_ref[tid_self].dev_val
								- (vl_now - mean_value) * dev_value;

							grad_cof[0] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0);
							grad_cof[1] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1);
							grad_cof[2] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0) * delta_x;
							grad_cof[3] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0) * delta_y;
							grad_cof[4] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1) * delta_x;
							grad_cof[5] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1) * delta_y;
							params[8] += powf(norm_diff, 2);
						}
					}
				}
				for (int ss = 0; ss < 6; ss++)
				{
					grad_cof[ss] = -2.0 * grad_cof[ss] * hess_ref[tid_self].dev_val;
				}
				params_temp[0] = grad_cof[0];
				params_temp[1] = grad_cof[1] - L21 * params_temp[0];
				params_temp[2] = grad_cof[2] - L31 * params_temp[0] - L32 * params_temp[1];
				params_temp[3] = grad_cof[3] - L41 * params_temp[0] - L42 * params_temp[1] - L43 * params_temp[2];
				params_temp[4] = grad_cof[4] - L51 * params_temp[0] - L52 * params_temp[1] - L53 * params_temp[2] - L54 * params_temp[3];
				params_temp[5] = grad_cof[5] - L61 * params_temp[0] - L62 * params_temp[1] - L63 * params_temp[2] - L64 * params_temp[3] - L65 * params_temp[4];
				delta_params[5] = params_temp[5] / D66;
				delta_params[4] = params_temp[4] / D55 - L65 * delta_params[5];
				delta_params[3] = params_temp[3] / D44 - L54 * delta_params[4] - L64 * delta_params[5];
				delta_params[2] = params_temp[2] / D33 - L43 * delta_params[3] - L53 * delta_params[4] - L63 * delta_params[5];
				delta_params[1] = params_temp[1] / D22 - L32 * delta_params[2] - L42 * delta_params[3] - L52 * delta_params[4] - L62 * delta_params[5];
				delta_params[0] = params_temp[0] / D11 - L21 * delta_params[1] - L31 * delta_params[2] - L41 * delta_params[3] - L51 * delta_params[4] - L61 * delta_params[5];

				params[9] = sqrtf(delta_params[0] * delta_params[0] + delta_params[1] * delta_params[1] + delta_params[2] * delta_params[2]
					+ delta_params[3] * delta_params[3] + delta_params[4] * delta_params[4] + delta_params[5] * delta_params[5]);
				denominator = delta_params[5] + delta_params[2] + delta_params[5] * delta_params[2] - delta_params[4] * delta_params[3] + 1;
				if (denominator == 0)
				{
					Result[tid_self].error_type = DIC_failed_type::Gradient_explosion;
					return;
				}
				add_v = params[2];
				add_u = params[3];
				add_dvp1 = params[4];
				add_dvp2 = params[5];
				add_dup1 = params[6];
				add_dup2 = params[7];

				params[2] = add_v - ((add_dvp1 + 1) * (delta_params[0] * (1 + delta_params[5]) - delta_params[1] * delta_params[3]) +
					add_dvp2 * (delta_params[1] * (1 + delta_params[2]) - delta_params[0] * delta_params[4])) / denominator;
				params[3] = add_u - ((add_dup2 + 1) * (delta_params[1] * (1 + delta_params[2]) - delta_params[0] * delta_params[4]) +
					add_dup1 * (delta_params[0] * (1 + delta_params[5]) - delta_params[1] * delta_params[3])) / denominator;
				params[4] = ((delta_params[5] + 1) * (add_dvp1 + 1) - delta_params[4] * add_dvp2) / denominator - 1;
				params[5] = (add_dvp2 * (delta_params[2] + 1) - delta_params[3] * (add_dvp1 + 1)) / denominator;
				params[6] = (add_dup1 * (delta_params[5] + 1) - delta_params[4] * (add_dup2 + 1)) / denominator;
				params[7] = ((delta_params[2] + 1) * (add_dup2 + 1) - delta_params[3] * add_dup1) / denominator - 1;
			}
		}
		break;
		}
	}
	break;
	case Liner_Interpolation:
	{
		switch (cross)
		{
		case Square_type:
		{
			while ((iter_now++) < max_iter && params[9] > stop_g && success)
			{
				mean_value = 0;
				dev_value = 0;
				Num_weight = 0;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
						tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

						tran_x_floor = floor(tran_x);
						tran_y_floor = floor(tran_y);
						if (tran_x_floor < 0 || tran_y_floor < 0 ||
							tran_x_floor >= hei || tran_y_floor >= wid)
						{
							Result[tid_self].error_type = DIC_failed_type::Out_of_borded;
							return;
						}
						tran_x_delta = tran_x - (float)tran_x_floor;
						tran_y_delta = tran_y - (float)tran_y_floor;
						temp_var_ind = tran_x_floor * wid + tran_y_floor;
						if (!bic_cur[temp_var_ind].valid)
						{
							Result[tid_self].error_type = DIC_failed_type::Out_of_borded;
							return;
						}
						f2 = tran_x_delta;
						v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 0) * f2;
						v2 = bic_cur[temp_var_ind].InterpCoef_mat(0, 1) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2;

						vl_now = v2;
						vl_now = vl_now * tran_y_delta + v1;
						mean_value += vl_now;

						Num_weight = Num_weight + 1;
					}
				}
				Num_weight_global = Num_weight;
				mean_value /= Num_weight;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
						tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

						tran_x_floor = floor(tran_x);
						tran_y_floor = floor(tran_y);
						tran_x_delta = tran_x - (float)tran_x_floor;
						tran_y_delta = tran_y - (float)tran_y_floor;
						temp_var_ind = tran_x_floor * wid + tran_y_floor;
						f2 = tran_x_delta;
						v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 0) * f2;
						v2 = bic_cur[temp_var_ind].InterpCoef_mat(0, 1) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2;

						vl_now = v2;
						vl_now = vl_now * tran_y_delta + v1;
						dev_value += powf(vl_now - mean_value, 2);
					}
				}
				dev_value = sqrt(dev_value);
				if (dev_value > 0)
				{
					dev_value = 1 / dev_value;
				}
				else
				{
					Result[tid_self].error_type = DIC_failed_type::No_texture;
					return;
				}
				float grad_cof[6];
				grad_cof[0] = 0;
				grad_cof[1] = 0;
				grad_cof[2] = 0;
				grad_cof[3] = 0;
				grad_cof[4] = 0;
				grad_cof[5] = 0;
				params[8] = 0;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
						tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

						tran_x_floor = floor(tran_x);
						tran_y_floor = floor(tran_y);
						tran_x_delta = tran_x - (float)tran_x_floor;
						tran_y_delta = tran_y - (float)tran_y_floor;
						temp_var_ind = tran_x_floor * wid + tran_y_floor;
						f2 = tran_x_delta;
						v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 0) * f2;
						v2 = bic_cur[temp_var_ind].InterpCoef_mat(0, 1) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2;

						vl_now = v2;
						vl_now = vl_now * tran_y_delta + v1;
						float  norm_diff = (Img_ref[pp + qq * hei] - hess_ref[tid_self].mean_val) * hess_ref[tid_self].dev_val
							- (vl_now - mean_value) * dev_value;

						grad_cof[0] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0);
						grad_cof[1] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1);
						grad_cof[2] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0) * delta_x;
						grad_cof[3] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0) * delta_y;
						grad_cof[4] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1) * delta_x;
						grad_cof[5] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1) * delta_y;
						params[8] += powf(norm_diff, 2);
					}
				}
				for (int ss = 0; ss < 6; ss++)
				{
					grad_cof[ss] = -2.0 * grad_cof[ss] * hess_ref[tid_self].dev_val;
				}
				params_temp[0] = grad_cof[0];
				params_temp[1] = grad_cof[1] - L21 * params_temp[0];
				params_temp[2] = grad_cof[2] - L31 * params_temp[0] - L32 * params_temp[1];
				params_temp[3] = grad_cof[3] - L41 * params_temp[0] - L42 * params_temp[1] - L43 * params_temp[2];
				params_temp[4] = grad_cof[4] - L51 * params_temp[0] - L52 * params_temp[1] - L53 * params_temp[2] - L54 * params_temp[3];
				params_temp[5] = grad_cof[5] - L61 * params_temp[0] - L62 * params_temp[1] - L63 * params_temp[2] - L64 * params_temp[3] - L65 * params_temp[4];
				delta_params[5] = params_temp[5] / D66;
				delta_params[4] = params_temp[4] / D55 - L65 * delta_params[5];
				delta_params[3] = params_temp[3] / D44 - L54 * delta_params[4] - L64 * delta_params[5];
				delta_params[2] = params_temp[2] / D33 - L43 * delta_params[3] - L53 * delta_params[4] - L63 * delta_params[5];
				delta_params[1] = params_temp[1] / D22 - L32 * delta_params[2] - L42 * delta_params[3] - L52 * delta_params[4] - L62 * delta_params[5];
				delta_params[0] = params_temp[0] / D11 - L21 * delta_params[1] - L31 * delta_params[2] - L41 * delta_params[3] - L51 * delta_params[4] - L61 * delta_params[5];

				params[9] = sqrtf(delta_params[0] * delta_params[0] + delta_params[1] * delta_params[1] + delta_params[2] * delta_params[2]
					+ delta_params[3] * delta_params[3] + delta_params[4] * delta_params[4] + delta_params[5] * delta_params[5]);
				denominator = delta_params[5] + delta_params[2] + delta_params[5] * delta_params[2] - delta_params[4] * delta_params[3] + 1;
				if (denominator == 0)
				{
					Result[tid_self].error_type = DIC_failed_type::Gradient_explosion;
					return;
				}
				add_v = params[2];
				add_u = params[3];
				add_dvp1 = params[4];
				add_dvp2 = params[5];
				add_dup1 = params[6];
				add_dup2 = params[7];

				params[2] = add_v - ((add_dvp1 + 1) * (delta_params[0] * (1 + delta_params[5]) - delta_params[1] * delta_params[3]) +
					add_dvp2 * (delta_params[1] * (1 + delta_params[2]) - delta_params[0] * delta_params[4])) / denominator;
				params[3] = add_u - ((add_dup2 + 1) * (delta_params[1] * (1 + delta_params[2]) - delta_params[0] * delta_params[4]) +
					add_dup1 * (delta_params[0] * (1 + delta_params[5]) - delta_params[1] * delta_params[3])) / denominator;
				params[4] = ((delta_params[5] + 1) * (add_dvp1 + 1) - delta_params[4] * add_dvp2) / denominator - 1;
				params[5] = (add_dvp2 * (delta_params[2] + 1) - delta_params[3] * (add_dvp1 + 1)) / denominator;
				params[6] = (add_dup1 * (delta_params[5] + 1) - delta_params[4] * (add_dup2 + 1)) / denominator;
				params[7] = ((delta_params[2] + 1) * (add_dup2 + 1) - delta_params[3] * add_dup1) / denominator - 1;
			}
		}
		break;
		default:
		{
			while ((iter_now++) < max_iter && params[9] > stop_g && success)
			{
				mean_value = 0;
				dev_value = 0;
				Num_weight = 0;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						if (((pp - ii) * (pp - ii) + (qq - jj) * (qq - jj)) <= dual_R)
						{
							tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
							tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

							tran_x_floor = floor(tran_x);
							tran_y_floor = floor(tran_y);
							if (tran_x_floor < 0 || tran_y_floor < 0 ||
								tran_x_floor >= hei || tran_y_floor >= wid)
							{
								Result[tid_self].error_type = DIC_failed_type::Out_of_borded;
								return;
							}
							tran_x_delta = tran_x - (float)tran_x_floor;
							tran_y_delta = tran_y - (float)tran_y_floor;
							temp_var_ind = tran_x_floor * wid + tran_y_floor;
							if (!bic_cur[temp_var_ind].valid)
							{
								Result[tid_self].error_type = DIC_failed_type::Out_of_borded;
								return;
							}
							f2 = tran_x_delta;
							v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 0) * f2;
							v2 = bic_cur[temp_var_ind].InterpCoef_mat(0, 1) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2;

							vl_now = v2;
							vl_now = vl_now * tran_y_delta + v1;
							mean_value += vl_now;
							Num_weight = Num_weight + 1;
						}
					}
				}
				Num_weight_global = Num_weight;
				mean_value /= Num_weight;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						if (((pp - ii) * (pp - ii) + (qq - jj) * (qq - jj)) <= dual_R)
						{
							tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
							tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

							tran_x_floor = floor(tran_x);
							tran_y_floor = floor(tran_y);
							tran_x_delta = tran_x - (float)tran_x_floor;
							tran_y_delta = tran_y - (float)tran_y_floor;
							temp_var_ind = tran_x_floor * wid + tran_y_floor;
							f2 = tran_x_delta;
							v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 0) * f2;
							v2 = bic_cur[temp_var_ind].InterpCoef_mat(0, 1) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2;

							vl_now = v2;
							vl_now = vl_now * tran_y_delta + v1;
							dev_value += powf(vl_now - mean_value, 2);

						}
					}
				}
				dev_value = sqrt(dev_value);
				if (dev_value > 0)
				{
					dev_value = 1 / dev_value;
				}
				else
				{
					Result[tid_self].error_type = DIC_failed_type::No_texture;
					return;
				}
				float grad_cof[6];
				grad_cof[0] = 0;
				grad_cof[1] = 0;
				grad_cof[2] = 0;
				grad_cof[3] = 0;
				grad_cof[4] = 0;
				grad_cof[5] = 0;
				params[8] = 0;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						if (((pp - ii) * (pp - ii) + (qq - jj) * (qq - jj)) <= dual_R)
						{
							tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
							tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

							tran_x_floor = floor(tran_x);
							tran_y_floor = floor(tran_y);
							tran_x_delta = tran_x - (float)tran_x_floor;
							tran_y_delta = tran_y - (float)tran_y_floor;
							temp_var_ind = tran_x_floor * wid + tran_y_floor;
							f2 = tran_x_delta;
							v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 0) * f2;
							v2 = bic_cur[temp_var_ind].InterpCoef_mat(0, 1) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2;

							vl_now = v2;
							vl_now = vl_now * tran_y_delta + v1;
							float  norm_diff = (Img_ref[pp + qq * hei] - hess_ref[tid_self].mean_val) * hess_ref[tid_self].dev_val
								- (vl_now - mean_value) * dev_value;
							grad_cof[0] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0);
							grad_cof[1] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1);
							grad_cof[2] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0) * delta_x;
							grad_cof[3] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0) * delta_y;
							grad_cof[4] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1) * delta_x;
							grad_cof[5] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1) * delta_y;
							params[8] += powf(norm_diff, 2);
						}
					}
				}
				for (int ss = 0; ss < 6; ss++)
				{
					grad_cof[ss] = -2.0 * grad_cof[ss] * hess_ref[tid_self].dev_val;
				}
				params_temp[0] = grad_cof[0];
				params_temp[1] = grad_cof[1] - L21 * params_temp[0];
				params_temp[2] = grad_cof[2] - L31 * params_temp[0] - L32 * params_temp[1];
				params_temp[3] = grad_cof[3] - L41 * params_temp[0] - L42 * params_temp[1] - L43 * params_temp[2];
				params_temp[4] = grad_cof[4] - L51 * params_temp[0] - L52 * params_temp[1] - L53 * params_temp[2] - L54 * params_temp[3];
				params_temp[5] = grad_cof[5] - L61 * params_temp[0] - L62 * params_temp[1] - L63 * params_temp[2] - L64 * params_temp[3] - L65 * params_temp[4];
				delta_params[5] = params_temp[5] / D66;
				delta_params[4] = params_temp[4] / D55 - L65 * delta_params[5];
				delta_params[3] = params_temp[3] / D44 - L54 * delta_params[4] - L64 * delta_params[5];
				delta_params[2] = params_temp[2] / D33 - L43 * delta_params[3] - L53 * delta_params[4] - L63 * delta_params[5];
				delta_params[1] = params_temp[1] / D22 - L32 * delta_params[2] - L42 * delta_params[3] - L52 * delta_params[4] - L62 * delta_params[5];
				delta_params[0] = params_temp[0] / D11 - L21 * delta_params[1] - L31 * delta_params[2] - L41 * delta_params[3] - L51 * delta_params[4] - L61 * delta_params[5];

				params[9] = sqrtf(delta_params[0] * delta_params[0] + delta_params[1] * delta_params[1] + delta_params[2] * delta_params[2]
					+ delta_params[3] * delta_params[3] + delta_params[4] * delta_params[4] + delta_params[5] * delta_params[5]);
				denominator = delta_params[5] + delta_params[2] + delta_params[5] * delta_params[2] - delta_params[4] * delta_params[3] + 1;
				if (denominator == 0)
				{
					Result[tid_self].error_type = DIC_failed_type::Gradient_explosion;
					return;
				}
				add_v = params[2];
				add_u = params[3];
				add_dvp1 = params[4];
				add_dvp2 = params[5];
				add_dup1 = params[6];
				add_dup2 = params[7];

				params[2] = add_v - ((add_dvp1 + 1) * (delta_params[0] * (1 + delta_params[5]) - delta_params[1] * delta_params[3]) +
					add_dvp2 * (delta_params[1] * (1 + delta_params[2]) - delta_params[0] * delta_params[4])) / denominator;
				params[3] = add_u - ((add_dup2 + 1) * (delta_params[1] * (1 + delta_params[2]) - delta_params[0] * delta_params[4]) +
					add_dup1 * (delta_params[0] * (1 + delta_params[5]) - delta_params[1] * delta_params[3])) / denominator;
				params[4] = ((delta_params[5] + 1) * (add_dvp1 + 1) - delta_params[4] * add_dvp2) / denominator - 1;
				params[5] = (add_dvp2 * (delta_params[2] + 1) - delta_params[3] * (add_dvp1 + 1)) / denominator;
				params[6] = (add_dup1 * (delta_params[5] + 1) - delta_params[4] * (add_dup2 + 1)) / denominator;
				params[7] = ((delta_params[2] + 1) * (add_dup2 + 1) - delta_params[3] * add_dup1) / denominator - 1;
			}
		}
		break;
		}
	}
	break;
	case Cubic_Interpolation:
	{
		switch (cross)
		{
		case Square_type:
		{
			while ((iter_now++) < max_iter && params[9] > stop_g && success)
			{
				mean_value = 0;
				dev_value = 0;
				Num_weight = 0;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
						tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

						tran_x_floor = floor(tran_x);
						tran_y_floor = floor(tran_y);
						if (tran_x_floor < 0 || tran_y_floor < 0 ||
							tran_x_floor >= hei || tran_y_floor >= wid)
						{
							Result[tid_self].error_type = DIC_failed_type::Out_of_borded;
							return;
						}
						tran_x_delta = tran_x - (float)tran_x_floor;
						tran_y_delta = tran_y - (float)tran_y_floor;
						temp_var_ind = tran_x_floor * wid + tran_y_floor;
						if (!bic_cur[temp_var_ind].valid)
						{
							Result[tid_self].error_type = DIC_failed_type::Out_of_borded;
							return;
						}
						f2 = tran_y_delta;
						f3 = f2 * tran_y_delta;
						f4 = f3 * tran_y_delta;
						v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(0, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(0, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(0, 3) * f4;
						v2 = bic_cur[temp_var_ind].InterpCoef_mat(1, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(1, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(1, 3) * f4;
						v3 = bic_cur[temp_var_ind].InterpCoef_mat(2, 0) + bic_cur[temp_var_ind].InterpCoef_mat(2, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(2, 3) * f4;
						v4 = bic_cur[temp_var_ind].InterpCoef_mat(3, 0) + bic_cur[temp_var_ind].InterpCoef_mat(3, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(3, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 3) * f4;

						vl_now = v4;
						vl_now = vl_now * tran_x_delta + v3;
						vl_now = vl_now * tran_x_delta + v2;
						vl_now = vl_now * tran_x_delta + v1;
						mean_value += vl_now;
						Num_weight = Num_weight + 1;
					}
				}
				Num_weight_global = Num_weight;
				mean_value /= Num_weight;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
						tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

						tran_x_floor = floor(tran_x);
						tran_y_floor = floor(tran_y);
						tran_x_delta = tran_x - (float)tran_x_floor;
						tran_y_delta = tran_y - (float)tran_y_floor;
						temp_var_ind = tran_x_floor * wid + tran_y_floor;
						f2 = tran_y_delta;
						f3 = f2 * tran_y_delta;
						f4 = f3 * tran_y_delta;
						v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(0, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(0, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(0, 3) * f4;
						v2 = bic_cur[temp_var_ind].InterpCoef_mat(1, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(1, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(1, 3) * f4;
						v3 = bic_cur[temp_var_ind].InterpCoef_mat(2, 0) + bic_cur[temp_var_ind].InterpCoef_mat(2, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(2, 3) * f4;
						v4 = bic_cur[temp_var_ind].InterpCoef_mat(3, 0) + bic_cur[temp_var_ind].InterpCoef_mat(3, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(3, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 3) * f4;

						vl_now = v4;
						vl_now = vl_now * tran_x_delta + v3;
						vl_now = vl_now * tran_x_delta + v2;
						vl_now = vl_now * tran_x_delta + v1;
						dev_value += powf(vl_now - mean_value, 2);
					}
				}
				dev_value = sqrt(dev_value);
				if (dev_value > 0)
				{
					dev_value = 1 / dev_value;
				}
				else
				{
					Result[tid_self].error_type = DIC_failed_type::No_texture;
					return;
				}
				float grad_cof[6];
				grad_cof[0] = 0;
				grad_cof[1] = 0;
				grad_cof[2] = 0;
				grad_cof[3] = 0;
				grad_cof[4] = 0;
				grad_cof[5] = 0;
				params[8] = 0;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
						tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

						tran_x_floor = floor(tran_x);
						tran_y_floor = floor(tran_y);
						tran_x_delta = tran_x - (float)tran_x_floor;
						tran_y_delta = tran_y - (float)tran_y_floor;
						temp_var_ind = tran_x_floor * wid + tran_y_floor;
						f2 = tran_y_delta;
						f3 = f2 * tran_y_delta;
						f4 = f3 * tran_y_delta;
						v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(0, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(0, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(0, 3) * f4;
						v2 = bic_cur[temp_var_ind].InterpCoef_mat(1, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(1, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(1, 3) * f4;
						v3 = bic_cur[temp_var_ind].InterpCoef_mat(2, 0) + bic_cur[temp_var_ind].InterpCoef_mat(2, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(2, 3) * f4;
						v4 = bic_cur[temp_var_ind].InterpCoef_mat(3, 0) + bic_cur[temp_var_ind].InterpCoef_mat(3, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(3, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 3) * f4;

						vl_now = v4;
						vl_now = vl_now * tran_x_delta + v3;
						vl_now = vl_now * tran_x_delta + v2;
						vl_now = vl_now * tran_x_delta + v1;
						float  norm_diff = (Img_ref[pp + qq * hei] - hess_ref[tid_self].mean_val) * hess_ref[tid_self].dev_val
							- (vl_now - mean_value) * dev_value;
						grad_cof[0] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0);
						grad_cof[1] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1);
						grad_cof[2] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0) * delta_x;
						grad_cof[3] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0) * delta_y;
						grad_cof[4] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1) * delta_x;
						grad_cof[5] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1) * delta_y;
						params[8] += powf(norm_diff, 2);
					}
				}
				for (int ss = 0; ss < 6; ss++)
				{
					grad_cof[ss] = -2.0 * grad_cof[ss] * hess_ref[tid_self].dev_val;
				}
				params_temp[0] = grad_cof[0];
				params_temp[1] = grad_cof[1] - L21 * params_temp[0];
				params_temp[2] = grad_cof[2] - L31 * params_temp[0] - L32 * params_temp[1];
				params_temp[3] = grad_cof[3] - L41 * params_temp[0] - L42 * params_temp[1] - L43 * params_temp[2];
				params_temp[4] = grad_cof[4] - L51 * params_temp[0] - L52 * params_temp[1] - L53 * params_temp[2] - L54 * params_temp[3];
				params_temp[5] = grad_cof[5] - L61 * params_temp[0] - L62 * params_temp[1] - L63 * params_temp[2] - L64 * params_temp[3] - L65 * params_temp[4];
				delta_params[5] = params_temp[5] / D66;
				delta_params[4] = params_temp[4] / D55 - L65 * delta_params[5];
				delta_params[3] = params_temp[3] / D44 - L54 * delta_params[4] - L64 * delta_params[5];
				delta_params[2] = params_temp[2] / D33 - L43 * delta_params[3] - L53 * delta_params[4] - L63 * delta_params[5];
				delta_params[1] = params_temp[1] / D22 - L32 * delta_params[2] - L42 * delta_params[3] - L52 * delta_params[4] - L62 * delta_params[5];
				delta_params[0] = params_temp[0] / D11 - L21 * delta_params[1] - L31 * delta_params[2] - L41 * delta_params[3] - L51 * delta_params[4] - L61 * delta_params[5];


				params[9] = sqrtf(delta_params[0] * delta_params[0] + delta_params[1] * delta_params[1] + delta_params[2] * delta_params[2]
					+ delta_params[3] * delta_params[3] + delta_params[4] * delta_params[4] + delta_params[5] * delta_params[5]);
				denominator = delta_params[5] + delta_params[2] + delta_params[5] * delta_params[2] - delta_params[4] * delta_params[3] + 1;

				if (denominator == 0)
				{
					Result[tid_self].error_type = DIC_failed_type::Gradient_explosion;
					return;
				}
				add_v = params[2];
				add_u = params[3];
				add_dvp1 = params[4];
				add_dvp2 = params[5];
				add_dup1 = params[6];
				add_dup2 = params[7];

				params[2] = add_v - ((add_dvp1 + 1) * (delta_params[0] * (1 + delta_params[5]) - delta_params[1] * delta_params[3]) +
					add_dvp2 * (delta_params[1] * (1 + delta_params[2]) - delta_params[0] * delta_params[4])) / denominator;
				params[3] = add_u - ((add_dup2 + 1) * (delta_params[1] * (1 + delta_params[2]) - delta_params[0] * delta_params[4]) +
					add_dup1 * (delta_params[0] * (1 + delta_params[5]) - delta_params[1] * delta_params[3])) / denominator;
				params[4] = ((delta_params[5] + 1) * (add_dvp1 + 1) - delta_params[4] * add_dvp2) / denominator - 1;
				params[5] = (add_dvp2 * (delta_params[2] + 1) - delta_params[3] * (add_dvp1 + 1)) / denominator;
				params[6] = (add_dup1 * (delta_params[5] + 1) - delta_params[4] * (add_dup2 + 1)) / denominator;
				params[7] = ((delta_params[2] + 1) * (add_dup2 + 1) - delta_params[3] * add_dup1) / denominator - 1;
			}
		}
		break;
		default:
		{
			while ((iter_now++) < max_iter && params[9] > stop_g && success)
			{
				mean_value = 0;
				dev_value = 0;
				Num_weight = 0;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						if (((pp - ii) * (pp - ii) + (qq - jj) * (qq - jj)) <= dual_R)
						{
							tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
							tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

							tran_x_floor = floor(tran_x);
							tran_y_floor = floor(tran_y);
							if (tran_x_floor < 0 || tran_y_floor < 0 ||
								tran_x_floor >= hei || tran_y_floor >= wid)
							{
								Result[tid_self].error_type = DIC_failed_type::Out_of_borded;
								return;
							}
							tran_x_delta = tran_x - (float)tran_x_floor;
							tran_y_delta = tran_y - (float)tran_y_floor;
							temp_var_ind = tran_x_floor * wid + tran_y_floor;
							if (!bic_cur[temp_var_ind].valid)
							{
								Result[tid_self].error_type = DIC_failed_type::Out_of_borded;
								return;
							}
							f2 = tran_y_delta;
							f3 = f2 * tran_y_delta;
							f4 = f3 * tran_y_delta;
							v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(0, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(0, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(0, 3) * f4;
							v2 = bic_cur[temp_var_ind].InterpCoef_mat(1, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(1, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(1, 3) * f4;
							v3 = bic_cur[temp_var_ind].InterpCoef_mat(2, 0) + bic_cur[temp_var_ind].InterpCoef_mat(2, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(2, 3) * f4;
							v4 = bic_cur[temp_var_ind].InterpCoef_mat(3, 0) + bic_cur[temp_var_ind].InterpCoef_mat(3, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(3, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 3) * f4;

							vl_now = v4;
							vl_now = vl_now * tran_x_delta + v3;
							vl_now = vl_now * tran_x_delta + v2;
							vl_now = vl_now * tran_x_delta + v1;
							mean_value += vl_now;
							Num_weight = Num_weight + 1;
						}
					}
				}
				Num_weight_global = Num_weight;
				mean_value /= Num_weight;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						if (((pp - ii) * (pp - ii) + (qq - jj) * (qq - jj)) <= dual_R)
						{
							tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
							tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

							tran_x_floor = floor(tran_x);
							tran_y_floor = floor(tran_y);
							tran_x_delta = tran_x - (float)tran_x_floor;
							tran_y_delta = tran_y - (float)tran_y_floor;
							temp_var_ind = tran_x_floor * wid + tran_y_floor;
							f2 = tran_y_delta;
							f3 = f2 * tran_y_delta;
							f4 = f3 * tran_y_delta;
							v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(0, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(0, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(0, 3) * f4;
							v2 = bic_cur[temp_var_ind].InterpCoef_mat(1, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(1, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(1, 3) * f4;
							v3 = bic_cur[temp_var_ind].InterpCoef_mat(2, 0) + bic_cur[temp_var_ind].InterpCoef_mat(2, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(2, 3) * f4;
							v4 = bic_cur[temp_var_ind].InterpCoef_mat(3, 0) + bic_cur[temp_var_ind].InterpCoef_mat(3, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(3, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 3) * f4;

							vl_now = v4;
							vl_now = vl_now * tran_x_delta + v3;
							vl_now = vl_now * tran_x_delta + v2;
							vl_now = vl_now * tran_x_delta + v1;
							dev_value += powf(vl_now - mean_value, 2);

						}
					}
				}
				dev_value = sqrt(dev_value);
				if (dev_value > 0)
				{
					dev_value = 1 / dev_value;
				}
				else
				{
					Result[tid_self].error_type = DIC_failed_type::No_texture;
					return;
				}
				float grad_cof[6];
				grad_cof[0] = 0;
				grad_cof[1] = 0;
				grad_cof[2] = 0;
				grad_cof[3] = 0;
				grad_cof[4] = 0;
				grad_cof[5] = 0;
				params[8] = 0;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						if (((pp - ii) * (pp - ii) + (qq - jj) * (qq - jj)) <= dual_R)
						{
							tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
							tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

							tran_x_floor = floor(tran_x);
							tran_y_floor = floor(tran_y);
							tran_x_delta = tran_x - (float)tran_x_floor;
							tran_y_delta = tran_y - (float)tran_y_floor;
							temp_var_ind = tran_x_floor * wid + tran_y_floor;
							f2 = tran_y_delta;
							f3 = f2 * tran_y_delta;
							f4 = f3 * tran_y_delta;
							v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(0, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(0, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(0, 3) * f4;
							v2 = bic_cur[temp_var_ind].InterpCoef_mat(1, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(1, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(1, 3) * f4;
							v3 = bic_cur[temp_var_ind].InterpCoef_mat(2, 0) + bic_cur[temp_var_ind].InterpCoef_mat(2, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(2, 3) * f4;
							v4 = bic_cur[temp_var_ind].InterpCoef_mat(3, 0) + bic_cur[temp_var_ind].InterpCoef_mat(3, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(3, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 3) * f4;

							vl_now = v4;
							vl_now = vl_now * tran_x_delta + v3;
							vl_now = vl_now * tran_x_delta + v2;
							vl_now = vl_now * tran_x_delta + v1;
							float  norm_diff = (Img_ref[pp + qq * hei] - hess_ref[tid_self].mean_val) * hess_ref[tid_self].dev_val
								- (vl_now - mean_value) * dev_value;
							grad_cof[0] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0);
							grad_cof[1] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1);
							grad_cof[2] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0) * delta_x;
							grad_cof[3] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0) * delta_y;
							grad_cof[4] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1) * delta_x;
							grad_cof[5] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1) * delta_y;
							params[8] += powf(norm_diff, 2);
						}
					}
				}
				for (int ss = 0; ss < 6; ss++)
				{
					grad_cof[ss] = -2.0 * grad_cof[ss] * hess_ref[tid_self].dev_val;
				}
				params_temp[0] = grad_cof[0];
				params_temp[1] = grad_cof[1] - L21 * params_temp[0];
				params_temp[2] = grad_cof[2] - L31 * params_temp[0] - L32 * params_temp[1];
				params_temp[3] = grad_cof[3] - L41 * params_temp[0] - L42 * params_temp[1] - L43 * params_temp[2];
				params_temp[4] = grad_cof[4] - L51 * params_temp[0] - L52 * params_temp[1] - L53 * params_temp[2] - L54 * params_temp[3];
				params_temp[5] = grad_cof[5] - L61 * params_temp[0] - L62 * params_temp[1] - L63 * params_temp[2] - L64 * params_temp[3] - L65 * params_temp[4];
				delta_params[5] = params_temp[5] / D66;
				delta_params[4] = params_temp[4] / D55 - L65 * delta_params[5];
				delta_params[3] = params_temp[3] / D44 - L54 * delta_params[4] - L64 * delta_params[5];
				delta_params[2] = params_temp[2] / D33 - L43 * delta_params[3] - L53 * delta_params[4] - L63 * delta_params[5];
				delta_params[1] = params_temp[1] / D22 - L32 * delta_params[2] - L42 * delta_params[3] - L52 * delta_params[4] - L62 * delta_params[5];
				delta_params[0] = params_temp[0] / D11 - L21 * delta_params[1] - L31 * delta_params[2] - L41 * delta_params[3] - L51 * delta_params[4] - L61 * delta_params[5];

				params[9] = sqrtf(delta_params[0] * delta_params[0] + delta_params[1] * delta_params[1] + delta_params[2] * delta_params[2]
					+ delta_params[3] * delta_params[3] + delta_params[4] * delta_params[4] + delta_params[5] * delta_params[5]);
				denominator = delta_params[5] + delta_params[2] + delta_params[5] * delta_params[2] - delta_params[4] * delta_params[3] + 1;
				if (denominator == 0)
				{
					Result[tid_self].error_type = DIC_failed_type::Gradient_explosion;
					return;
				}
				add_v = params[2];
				add_u = params[3];
				add_dvp1 = params[4];
				add_dvp2 = params[5];
				add_dup1 = params[6];
				add_dup2 = params[7];

				params[2] = add_v - ((add_dvp1 + 1) * (delta_params[0] * (1 + delta_params[5]) - delta_params[1] * delta_params[3]) +
					add_dvp2 * (delta_params[1] * (1 + delta_params[2]) - delta_params[0] * delta_params[4])) / denominator;
				params[3] = add_u - ((add_dup2 + 1) * (delta_params[1] * (1 + delta_params[2]) - delta_params[0] * delta_params[4]) +
					add_dup1 * (delta_params[0] * (1 + delta_params[5]) - delta_params[1] * delta_params[3])) / denominator;
				params[4] = ((delta_params[5] + 1) * (add_dvp1 + 1) - delta_params[4] * add_dvp2) / denominator - 1;
				params[5] = (add_dvp2 * (delta_params[2] + 1) - delta_params[3] * (add_dvp1 + 1)) / denominator;
				params[6] = (add_dup1 * (delta_params[5] + 1) - delta_params[4] * (add_dup2 + 1)) / denominator;
				params[7] = ((delta_params[2] + 1) * (add_dup2 + 1) - delta_params[3] * add_dup1) / denominator - 1;
			}
		}
		break;
		}
	}
	break;
	default:
	{
		switch (cross)
		{
		case Square_type:
		{
			while ((iter_now++) < max_iter && params[9] > stop_g && success)
			{
				mean_value = 0;
				dev_value = 0;
				Num_weight = 0;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
						tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

						tran_x_floor = floor(tran_x);
						tran_y_floor = floor(tran_y);
						if (tran_x_floor < 0 || tran_y_floor < 0 ||
							tran_x_floor >= hei || tran_y_floor >= wid)
						{
							Result[tid_self].error_type = DIC_failed_type::Out_of_borded;
							return;
						}
						tran_x_delta = tran_x - (float)tran_x_floor;
						tran_y_delta = tran_y - (float)tran_y_floor;
						temp_var_ind = tran_x_floor * wid + tran_y_floor;
						if (!bic_cur[temp_var_ind].valid)
						{
							Result[tid_self].error_type = DIC_failed_type::Out_of_borded;
							return;
						}
						f2 = tran_x_delta;
						f3 = f2 * tran_x_delta;
						f4 = f3 * tran_x_delta;
						f5 = f4 * tran_x_delta;
						f6 = f5 * tran_x_delta;
						v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 0) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 0) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 0) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 0) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 0) * f6;
						v2 = bic_cur[temp_var_ind].InterpCoef_mat(0, 1) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 1) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 1) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 1) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 1) * f6;
						v3 = bic_cur[temp_var_ind].InterpCoef_mat(0, 2) + bic_cur[temp_var_ind].InterpCoef_mat(1, 2) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 2) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 2) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 2) * f6;
						v4 = bic_cur[temp_var_ind].InterpCoef_mat(0, 3) + bic_cur[temp_var_ind].InterpCoef_mat(1, 3) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 3) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 3) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 3) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 3) * f6;
						v5 = bic_cur[temp_var_ind].InterpCoef_mat(0, 4) + bic_cur[temp_var_ind].InterpCoef_mat(1, 4) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 4) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 4) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 4) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 4) * f6;
						v6 = bic_cur[temp_var_ind].InterpCoef_mat(0, 5) + bic_cur[temp_var_ind].InterpCoef_mat(1, 5) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 5) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 5) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 5) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 5) * f6;
						vl_now = v6;
						vl_now = vl_now * tran_y_delta + v5;
						vl_now = vl_now * tran_y_delta + v4;
						vl_now = vl_now * tran_y_delta + v3;
						vl_now = vl_now * tran_y_delta + v2;
						vl_now = vl_now * tran_y_delta + v1;
						mean_value += vl_now;

						Num_weight = Num_weight + 1;
					}
				}
				Num_weight_global = Num_weight;
				mean_value /= Num_weight;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
						tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

						tran_x_floor = floor(tran_x);
						tran_y_floor = floor(tran_y);
						tran_x_delta = tran_x - (float)tran_x_floor;
						tran_y_delta = tran_y - (float)tran_y_floor;
						temp_var_ind = tran_x_floor * wid + tran_y_floor;
						f2 = tran_x_delta;
						f3 = f2 * tran_x_delta;
						f4 = f3 * tran_x_delta;
						f5 = f4 * tran_x_delta;
						f6 = f5 * tran_x_delta;
						v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 0) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 0) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 0) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 0) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 0) * f6;
						v2 = bic_cur[temp_var_ind].InterpCoef_mat(0, 1) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 1) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 1) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 1) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 1) * f6;
						v3 = bic_cur[temp_var_ind].InterpCoef_mat(0, 2) + bic_cur[temp_var_ind].InterpCoef_mat(1, 2) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 2) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 2) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 2) * f6;
						v4 = bic_cur[temp_var_ind].InterpCoef_mat(0, 3) + bic_cur[temp_var_ind].InterpCoef_mat(1, 3) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 3) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 3) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 3) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 3) * f6;
						v5 = bic_cur[temp_var_ind].InterpCoef_mat(0, 4) + bic_cur[temp_var_ind].InterpCoef_mat(1, 4) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 4) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 4) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 4) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 4) * f6;
						v6 = bic_cur[temp_var_ind].InterpCoef_mat(0, 5) + bic_cur[temp_var_ind].InterpCoef_mat(1, 5) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 5) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 5) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 5) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 5) * f6;
						vl_now = v6;
						vl_now = vl_now * tran_y_delta + v5;
						vl_now = vl_now * tran_y_delta + v4;
						vl_now = vl_now * tran_y_delta + v3;
						vl_now = vl_now * tran_y_delta + v2;
						vl_now = vl_now * tran_y_delta + v1;
						dev_value += powf(vl_now - mean_value, 2);
					}
				}
				dev_value = sqrt(dev_value);
				if (dev_value > 0)
				{
					dev_value = 1 / dev_value;
				}
				else
				{
					Result[tid_self].error_type = DIC_failed_type::No_texture;
					return;
				}
				float grad_cof[6];
				grad_cof[0] = 0;
				grad_cof[1] = 0;
				grad_cof[2] = 0;
				grad_cof[3] = 0;
				grad_cof[4] = 0;
				grad_cof[5] = 0;
				params[8] = 0;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
						tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

						tran_x_floor = floor(tran_x);
						tran_y_floor = floor(tran_y);
						tran_x_delta = tran_x - (float)tran_x_floor;
						tran_y_delta = tran_y - (float)tran_y_floor;
						temp_var_ind = tran_x_floor * wid + tran_y_floor;
						f2 = tran_x_delta;
						f3 = f2 * tran_x_delta;
						f4 = f3 * tran_x_delta;
						f5 = f4 * tran_x_delta;
						f6 = f5 * tran_x_delta;
						v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 0) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 0) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 0) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 0) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 0) * f6;
						v2 = bic_cur[temp_var_ind].InterpCoef_mat(0, 1) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 1) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 1) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 1) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 1) * f6;
						v3 = bic_cur[temp_var_ind].InterpCoef_mat(0, 2) + bic_cur[temp_var_ind].InterpCoef_mat(1, 2) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 2) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 2) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 2) * f6;
						v4 = bic_cur[temp_var_ind].InterpCoef_mat(0, 3) + bic_cur[temp_var_ind].InterpCoef_mat(1, 3) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 3) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 3) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 3) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 3) * f6;
						v5 = bic_cur[temp_var_ind].InterpCoef_mat(0, 4) + bic_cur[temp_var_ind].InterpCoef_mat(1, 4) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 4) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 4) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 4) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 4) * f6;
						v6 = bic_cur[temp_var_ind].InterpCoef_mat(0, 5) + bic_cur[temp_var_ind].InterpCoef_mat(1, 5) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 5) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 5) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 5) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 5) * f6;
						vl_now = v6;
						vl_now = vl_now * tran_y_delta + v5;
						vl_now = vl_now * tran_y_delta + v4;
						vl_now = vl_now * tran_y_delta + v3;
						vl_now = vl_now * tran_y_delta + v2;
						vl_now = vl_now * tran_y_delta + v1;
						float  norm_diff = (Img_ref[pp + qq * hei] - hess_ref[tid_self].mean_val) * hess_ref[tid_self].dev_val
							- (vl_now - mean_value) * dev_value;

						grad_cof[0] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0);
						grad_cof[1] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1);
						grad_cof[2] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0) * delta_x;
						grad_cof[3] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0) * delta_y;
						grad_cof[4] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1) * delta_x;
						grad_cof[5] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1) * delta_y;
						params[8] += powf(norm_diff, 2);
					}
				}
				for (int ss = 0; ss < 6; ss++)
				{
					grad_cof[ss] = -2.0 * grad_cof[ss] * hess_ref[tid_self].dev_val;
				}
				params_temp[0] = grad_cof[0];
				params_temp[1] = grad_cof[1] - L21 * params_temp[0];
				params_temp[2] = grad_cof[2] - L31 * params_temp[0] - L32 * params_temp[1];
				params_temp[3] = grad_cof[3] - L41 * params_temp[0] - L42 * params_temp[1] - L43 * params_temp[2];
				params_temp[4] = grad_cof[4] - L51 * params_temp[0] - L52 * params_temp[1] - L53 * params_temp[2] - L54 * params_temp[3];
				params_temp[5] = grad_cof[5] - L61 * params_temp[0] - L62 * params_temp[1] - L63 * params_temp[2] - L64 * params_temp[3] - L65 * params_temp[4];
				delta_params[5] = params_temp[5] / D66;
				delta_params[4] = params_temp[4] / D55 - L65 * delta_params[5];
				delta_params[3] = params_temp[3] / D44 - L54 * delta_params[4] - L64 * delta_params[5];
				delta_params[2] = params_temp[2] / D33 - L43 * delta_params[3] - L53 * delta_params[4] - L63 * delta_params[5];
				delta_params[1] = params_temp[1] / D22 - L32 * delta_params[2] - L42 * delta_params[3] - L52 * delta_params[4] - L62 * delta_params[5];
				delta_params[0] = params_temp[0] / D11 - L21 * delta_params[1] - L31 * delta_params[2] - L41 * delta_params[3] - L51 * delta_params[4] - L61 * delta_params[5];

				params[9] = sqrtf(delta_params[0] * delta_params[0] + delta_params[1] * delta_params[1] + delta_params[2] * delta_params[2]
					+ delta_params[3] * delta_params[3] + delta_params[4] * delta_params[4] + delta_params[5] * delta_params[5]);
				denominator = delta_params[5] + delta_params[2] + delta_params[5] * delta_params[2] - delta_params[4] * delta_params[3] + 1;
				if (denominator == 0)
				{
					Result[tid_self].error_type = DIC_failed_type::Gradient_explosion;
					return;
				}
				add_v = params[2];
				add_u = params[3];
				add_dvp1 = params[4];
				add_dvp2 = params[5];
				add_dup1 = params[6];
				add_dup2 = params[7];

				params[2] = add_v - ((add_dvp1 + 1) * (delta_params[0] * (1 + delta_params[5]) - delta_params[1] * delta_params[3]) +
					add_dvp2 * (delta_params[1] * (1 + delta_params[2]) - delta_params[0] * delta_params[4])) / denominator;
				params[3] = add_u - ((add_dup2 + 1) * (delta_params[1] * (1 + delta_params[2]) - delta_params[0] * delta_params[4]) +
					add_dup1 * (delta_params[0] * (1 + delta_params[5]) - delta_params[1] * delta_params[3])) / denominator;
				params[4] = ((delta_params[5] + 1) * (add_dvp1 + 1) - delta_params[4] * add_dvp2) / denominator - 1;
				params[5] = (add_dvp2 * (delta_params[2] + 1) - delta_params[3] * (add_dvp1 + 1)) / denominator;
				params[6] = (add_dup1 * (delta_params[5] + 1) - delta_params[4] * (add_dup2 + 1)) / denominator;
				params[7] = ((delta_params[2] + 1) * (add_dup2 + 1) - delta_params[3] * add_dup1) / denominator - 1;
			}
		}
		break;
		default:
		{
			while ((iter_now++) < max_iter && params[9] > stop_g && success)
			{
				mean_value = 0;
				dev_value = 0;
				Num_weight = 0;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						if (((pp - ii) * (pp - ii) + (qq - jj) * (qq - jj)) <= dual_R)
						{
							tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
							tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

							tran_x_floor = floor(tran_x);
							tran_y_floor = floor(tran_y);
							if (tran_x_floor < 0 || tran_y_floor < 0 ||
								tran_x_floor >= hei || tran_y_floor >= wid)
							{
								Result[tid_self].error_type = DIC_failed_type::Out_of_borded;
								return;
							}
							tran_x_delta = tran_x - (float)tran_x_floor;
							tran_y_delta = tran_y - (float)tran_y_floor;
							temp_var_ind = tran_x_floor * wid + tran_y_floor;
							if (!bic_cur[temp_var_ind].valid)
							{
								Result[tid_self].error_type = DIC_failed_type::Out_of_borded;
								return;
							}
							f2 = tran_x_delta;
							f3 = f2 * tran_x_delta;
							f4 = f3 * tran_x_delta;
							f5 = f4 * tran_x_delta;
							f6 = f5 * tran_x_delta;
							v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 0) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 0) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 0) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 0) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 0) * f6;
							v2 = bic_cur[temp_var_ind].InterpCoef_mat(0, 1) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 1) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 1) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 1) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 1) * f6;
							v3 = bic_cur[temp_var_ind].InterpCoef_mat(0, 2) + bic_cur[temp_var_ind].InterpCoef_mat(1, 2) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 2) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 2) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 2) * f6;
							v4 = bic_cur[temp_var_ind].InterpCoef_mat(0, 3) + bic_cur[temp_var_ind].InterpCoef_mat(1, 3) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 3) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 3) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 3) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 3) * f6;
							v5 = bic_cur[temp_var_ind].InterpCoef_mat(0, 4) + bic_cur[temp_var_ind].InterpCoef_mat(1, 4) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 4) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 4) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 4) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 4) * f6;
							v6 = bic_cur[temp_var_ind].InterpCoef_mat(0, 5) + bic_cur[temp_var_ind].InterpCoef_mat(1, 5) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 5) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 5) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 5) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 5) * f6;
							vl_now = v6;
							vl_now = vl_now * tran_y_delta + v5;
							vl_now = vl_now * tran_y_delta + v4;
							vl_now = vl_now * tran_y_delta + v3;
							vl_now = vl_now * tran_y_delta + v2;
							vl_now = vl_now * tran_y_delta + v1;
							mean_value += vl_now;
							Num_weight = Num_weight + 1;
						}
					}
				}
				Num_weight_global = Num_weight;
				mean_value /= Num_weight;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						if (((pp - ii) * (pp - ii) + (qq - jj) * (qq - jj)) <= dual_R)
						{
							tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
							tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

							tran_x_floor = floor(tran_x);
							tran_y_floor = floor(tran_y);
							tran_x_delta = tran_x - (float)tran_x_floor;
							tran_y_delta = tran_y - (float)tran_y_floor;
							temp_var_ind = tran_x_floor * wid + tran_y_floor;
							f2 = tran_x_delta;
							f3 = f2 * tran_x_delta;
							f4 = f3 * tran_x_delta;
							f5 = f4 * tran_x_delta;
							f6 = f5 * tran_x_delta;
							v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 0) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 0) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 0) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 0) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 0) * f6;
							v2 = bic_cur[temp_var_ind].InterpCoef_mat(0, 1) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 1) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 1) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 1) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 1) * f6;
							v3 = bic_cur[temp_var_ind].InterpCoef_mat(0, 2) + bic_cur[temp_var_ind].InterpCoef_mat(1, 2) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 2) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 2) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 2) * f6;
							v4 = bic_cur[temp_var_ind].InterpCoef_mat(0, 3) + bic_cur[temp_var_ind].InterpCoef_mat(1, 3) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 3) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 3) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 3) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 3) * f6;
							v5 = bic_cur[temp_var_ind].InterpCoef_mat(0, 4) + bic_cur[temp_var_ind].InterpCoef_mat(1, 4) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 4) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 4) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 4) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 4) * f6;
							v6 = bic_cur[temp_var_ind].InterpCoef_mat(0, 5) + bic_cur[temp_var_ind].InterpCoef_mat(1, 5) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 5) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 5) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 5) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 5) * f6;
							vl_now = v6;
							vl_now = vl_now * tran_y_delta + v5;
							vl_now = vl_now * tran_y_delta + v4;
							vl_now = vl_now * tran_y_delta + v3;
							vl_now = vl_now * tran_y_delta + v2;
							vl_now = vl_now * tran_y_delta + v1;
							dev_value += powf(vl_now - mean_value, 2);

						}
					}
				}
				dev_value = sqrt(dev_value);
				if (dev_value > 0)
				{
					dev_value = 1 / dev_value;
				}
				else
				{
					Result[tid_self].error_type = DIC_failed_type::No_texture;
					return;
				}
				float grad_cof[6];
				grad_cof[0] = 0;
				grad_cof[1] = 0;
				grad_cof[2] = 0;
				grad_cof[3] = 0;
				grad_cof[4] = 0;
				grad_cof[5] = 0;
				params[8] = 0;
				for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
				{
					for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
					{
						delta_x = pp - ii;
						delta_y = qq - jj;
						if (((pp - ii) * (pp - ii) + (qq - jj) * (qq - jj)) <= dual_R)
						{
							tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
							tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

							tran_x_floor = floor(tran_x);
							tran_y_floor = floor(tran_y);
							tran_x_delta = tran_x - (float)tran_x_floor;
							tran_y_delta = tran_y - (float)tran_y_floor;
							temp_var_ind = tran_x_floor * wid + tran_y_floor;
							f2 = tran_x_delta;
							f3 = f2 * tran_x_delta;
							f4 = f3 * tran_x_delta;
							f5 = f4 * tran_x_delta;
							f6 = f5 * tran_x_delta;
							v1 = bic_cur[temp_var_ind].InterpCoef_mat(0, 0) + bic_cur[temp_var_ind].InterpCoef_mat(1, 0) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 0) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 0) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 0) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 0) * f6;
							v2 = bic_cur[temp_var_ind].InterpCoef_mat(0, 1) + bic_cur[temp_var_ind].InterpCoef_mat(1, 1) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 1) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 1) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 1) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 1) * f6;
							v3 = bic_cur[temp_var_ind].InterpCoef_mat(0, 2) + bic_cur[temp_var_ind].InterpCoef_mat(1, 2) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 2) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 2) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 2) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 2) * f6;
							v4 = bic_cur[temp_var_ind].InterpCoef_mat(0, 3) + bic_cur[temp_var_ind].InterpCoef_mat(1, 3) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 3) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 3) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 3) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 3) * f6;
							v5 = bic_cur[temp_var_ind].InterpCoef_mat(0, 4) + bic_cur[temp_var_ind].InterpCoef_mat(1, 4) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 4) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 4) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 4) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 4) * f6;
							v6 = bic_cur[temp_var_ind].InterpCoef_mat(0, 5) + bic_cur[temp_var_ind].InterpCoef_mat(1, 5) * f2 + bic_cur[temp_var_ind].InterpCoef_mat(2, 5) * f3 + bic_cur[temp_var_ind].InterpCoef_mat(3, 5) * f4 + bic_cur[temp_var_ind].InterpCoef_mat(4, 5) * f5 + bic_cur[temp_var_ind].InterpCoef_mat(5, 5) * f6;
							vl_now = v6;
							vl_now = vl_now * tran_y_delta + v5;
							vl_now = vl_now * tran_y_delta + v4;
							vl_now = vl_now * tran_y_delta + v3;
							vl_now = vl_now * tran_y_delta + v2;
							vl_now = vl_now * tran_y_delta + v1;
							float  norm_diff = (Img_ref[pp + qq * hei] - hess_ref[tid_self].mean_val) * hess_ref[tid_self].dev_val
								- (vl_now - mean_value) * dev_value;
							grad_cof[0] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0);
							grad_cof[1] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1);
							grad_cof[2] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0) * delta_x;
							grad_cof[3] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(1, 0) * delta_y;
							grad_cof[4] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1) * delta_x;
							grad_cof[5] += norm_diff * bic_ref[pp * wid + qq].InterpCoef_mat(0, 1) * delta_y;
							params[8] += powf(norm_diff, 2);
						}
					}
				}
				for (int ss = 0; ss < 6; ss++)
				{
					grad_cof[ss] = -2.0 * grad_cof[ss] * hess_ref[tid_self].dev_val;
				}
				params_temp[0] = grad_cof[0];
				params_temp[1] = grad_cof[1] - L21 * params_temp[0];
				params_temp[2] = grad_cof[2] - L31 * params_temp[0] - L32 * params_temp[1];
				params_temp[3] = grad_cof[3] - L41 * params_temp[0] - L42 * params_temp[1] - L43 * params_temp[2];
				params_temp[4] = grad_cof[4] - L51 * params_temp[0] - L52 * params_temp[1] - L53 * params_temp[2] - L54 * params_temp[3];
				params_temp[5] = grad_cof[5] - L61 * params_temp[0] - L62 * params_temp[1] - L63 * params_temp[2] - L64 * params_temp[3] - L65 * params_temp[4];
				delta_params[5] = params_temp[5] / D66;
				delta_params[4] = params_temp[4] / D55 - L65 * delta_params[5];
				delta_params[3] = params_temp[3] / D44 - L54 * delta_params[4] - L64 * delta_params[5];
				delta_params[2] = params_temp[2] / D33 - L43 * delta_params[3] - L53 * delta_params[4] - L63 * delta_params[5];
				delta_params[1] = params_temp[1] / D22 - L32 * delta_params[2] - L42 * delta_params[3] - L52 * delta_params[4] - L62 * delta_params[5];
				delta_params[0] = params_temp[0] / D11 - L21 * delta_params[1] - L31 * delta_params[2] - L41 * delta_params[3] - L51 * delta_params[4] - L61 * delta_params[5];


				params[9] = sqrtf(delta_params[0] * delta_params[0] + delta_params[1] * delta_params[1] + delta_params[2] * delta_params[2]
					+ delta_params[3] * delta_params[3] + delta_params[4] * delta_params[4] + delta_params[5] * delta_params[5]);
				denominator = delta_params[5] + delta_params[2] + delta_params[5] * delta_params[2] - delta_params[4] * delta_params[3] + 1;
				if (denominator == 0)
				{
					Result[tid_self].error_type = DIC_failed_type::Gradient_explosion;
					return;
				}
				add_v = params[2];
				add_u = params[3];
				add_dvp1 = params[4];
				add_dvp2 = params[5];
				add_dup1 = params[6];
				add_dup2 = params[7];

				params[2] = add_v - ((add_dvp1 + 1) * (delta_params[0] * (1 + delta_params[5]) - delta_params[1] * delta_params[3]) +
					add_dvp2 * (delta_params[1] * (1 + delta_params[2]) - delta_params[0] * delta_params[4])) / denominator;
				params[3] = add_u - ((add_dup2 + 1) * (delta_params[1] * (1 + delta_params[2]) - delta_params[0] * delta_params[4]) +
					add_dup1 * (delta_params[0] * (1 + delta_params[5]) - delta_params[1] * delta_params[3])) / denominator;
				params[4] = ((delta_params[5] + 1) * (add_dvp1 + 1) - delta_params[4] * add_dvp2) / denominator - 1;
				params[5] = (add_dvp2 * (delta_params[2] + 1) - delta_params[3] * (add_dvp1 + 1)) / denominator;
				params[6] = (add_dup1 * (delta_params[5] + 1) - delta_params[4] * (add_dup2 + 1)) / denominator;
				params[7] = ((delta_params[2] + 1) * (add_dup2 + 1) - delta_params[3] * add_dup1) / denominator - 1;
			}
		}
		break;
		}
	}
	break;
	}

	if (params[8] != 0 && sqrt(params[8] / Num_weight_global) < Min_error)
	{
		Result[tid_self].valid = true;
		Result[tid_self].Cur_pixel.x = ii + params[2];
		Result[tid_self].Cur_pixel.y = jj + params[3];
		Result[tid_self].Displace_pixel.x = params[2];
		Result[tid_self].Displace_pixel.y = params[3];
		Result[tid_self].dudp1 = params[4];
		Result[tid_self].dudp2 = params[5];
		Result[tid_self].dvdp1 = params[6];
		Result[tid_self].dvdp2 = params[7];
		Result[tid_self].C_LS = params[8];
		Result[tid_self].grad = params[9];
		Result[tid_self].C_LS_ABS = sqrt(params[8] / Num_weight_global);
		Result[tid_self].iter = iter_now;
		return;
	}
}


//extern "C" bool Calculation_initial_gpu_float(float* Img_ref, float* Img_cur, float* mask_matrix, 
//	float* mean_matrix_ref, float* mean_matrix_cur, DIC_Result_2D_struct * Img_result, 
//	int imgW, int imgH, int window_R, int search_R, float Min_corr, Window_Cross_type cross)
//{
//	dim3 blockSize(128);
//	dim3 gridSize((imgH * imgW + blockSize.x - 1) / blockSize.x);
//	float* Image_ref_data;
//	HANDLE_ERROR(cudaMalloc((void**)&Image_ref_data, sizeof(float) * imgH * imgW));
//	HANDLE_ERROR(cudaMemcpy(Image_ref_data, Img_ref, sizeof(float) * imgH * imgW, cudaMemcpyHostToDevice));
//	float* Image_cur_data;
//	HANDLE_ERROR(cudaMalloc((void**)&Image_cur_data, sizeof(float) * imgH * imgW));
//	HANDLE_ERROR(cudaMemcpy(Image_cur_data, Img_cur, sizeof(float) * imgH * imgW, cudaMemcpyHostToDevice));
//	float* mask_data;
//	HANDLE_ERROR(cudaMalloc((void**)&mask_data, sizeof(float) * imgH * imgW));
//	HANDLE_ERROR(cudaMemcpy(mask_data, mask_matrix, sizeof(float) * imgH * imgW, cudaMemcpyHostToDevice));
//	float* Image_ref_data_mean;
//	HANDLE_ERROR(cudaMalloc((void**)&Image_ref_data_mean, sizeof(float) * imgH * imgW));
//	HANDLE_ERROR(cudaMemcpy(Image_ref_data_mean, mean_matrix_ref, sizeof(float) * imgH * imgW, cudaMemcpyHostToDevice));
//	float* Image_cur_data_mean;
//	HANDLE_ERROR(cudaMalloc((void**)&Image_cur_data_mean, sizeof(float) * imgH * imgW));
//	HANDLE_ERROR(cudaMemcpy(Image_cur_data_mean, mean_matrix_cur, sizeof(float) * imgH * imgW, cudaMemcpyHostToDevice));
//	DIC_Result_2D_struct* Image_result_data;
//	HANDLE_ERROR(cudaMalloc((void**)&Image_result_data, sizeof(DIC_Result_2D_struct) * imgH * imgW));
//
//	Get_initial_guass_float << <gridSize, blockSize >> > (Image_ref_data, Image_cur_data, mask_data, Image_ref_data_mean, Image_cur_data_mean, 
//		Image_result_data, imgW, imgH, window_R, search_R, Min_corr, cross);
//
//	HANDLE_ERROR(cudaMemcpy(Img_result, Image_result_data, sizeof(DIC_Result_2D_struct) * imgH * imgW, cudaMemcpyDeviceToHost));
//
//	cudaFree(Image_ref_data);
//	cudaFree(Image_cur_data);
//	cudaFree(mask_data);
//	cudaFree(Image_ref_data_mean);
//	cudaFree(Image_cur_data_mean);
//	cudaFree(Image_result_data);
//
//	return true;
//}
//extern "C" bool calculation_icgn_gpu_float(float* Img_ref, float* Img_cur, Hess_struct * hess_ref, InterpCoef_struct * bic_ref, InterpCoef_struct * bic_cur,
//	DIC_Result_2D_struct *Img_result, int imgW, int imgH, int window_R, int search_R, float Min_corr, float Min_error, Mean_struct * Cur_Image_mean,
//	float stop_g = 1e-6, int max_iter = 100, Window_Cross_type cross = Window_Cross_type::Circle_type, Interpolation_method interp = Interpolation_method::Quintic_Interpolation)
//{
//	dim3 blockSize(128);
//	dim3 gridSize((imgH * imgW + blockSize.x - 1) / blockSize.x);
//	float* Image_ref_data;
//	HANDLE_ERROR(cudaMalloc((void**)&Image_ref_data, sizeof(float) * imgH * imgW));
//	HANDLE_ERROR(cudaMemcpy(Image_ref_data, Img_ref, sizeof(float) * imgH * imgW, cudaMemcpyHostToDevice));
//	float* Image_cur_data;
//	HANDLE_ERROR(cudaMalloc((void**)&Image_cur_data, sizeof(float) * imgH * imgW));
//	HANDLE_ERROR(cudaMemcpy(Image_cur_data, Img_cur, sizeof(float) * imgH * imgW, cudaMemcpyHostToDevice));
//
//	Hess_struct* Hess_ref_data;
//	HANDLE_ERROR(cudaMalloc((void**)&Hess_ref_data, sizeof(Hess_struct) * imgH * imgW));
//	HANDLE_ERROR(cudaMemcpy(Hess_ref_data, hess_ref, sizeof(Hess_struct) * imgH * imgW, cudaMemcpyHostToDevice));
//
//	InterpCoef_struct* Bic_ref_data;
//	HANDLE_ERROR(cudaMalloc((void**)&Bic_ref_data, sizeof(InterpCoef_struct) * imgH * imgW));
//	HANDLE_ERROR(cudaMemcpy(Bic_ref_data, bic_ref, sizeof(InterpCoef_struct) * imgH * imgW, cudaMemcpyHostToDevice));
//	InterpCoef_struct* Bic_cur_data;
//	HANDLE_ERROR(cudaMalloc((void**)&Bic_cur_data, sizeof(InterpCoef_struct) * imgH * imgW));
//	HANDLE_ERROR(cudaMemcpy(Bic_cur_data, bic_cur, sizeof(InterpCoef_struct) * imgH * imgW, cudaMemcpyHostToDevice));
//
//	Mean_struct* dev_mean_cur;
//	HANDLE_ERROR(cudaMalloc((void**)&dev_mean_cur, sizeof(Mean_struct) * imgH * imgW));
//	HANDLE_ERROR(cudaMemcpy(dev_mean_cur, Cur_Image_mean, sizeof(Mean_struct) * imgH * imgW, cudaMemcpyHostToDevice));
//
//	DIC_Result_2D_struct* Image_result_data;
//	HANDLE_ERROR(cudaMalloc((void**)&Image_result_data, sizeof(DIC_Result_2D_struct) * imgH * imgW));
//	HANDLE_ERROR(cudaMemcpy(Image_result_data, Img_result, sizeof(DIC_Result_2D_struct) * imgH * imgW, cudaMemcpyHostToDevice));
//
//	Get_icgn_float << <gridSize, blockSize >> > (Image_ref_data, Image_cur_data, Hess_ref_data, Bic_ref_data, Bic_cur_data,
//		Image_result_data, imgW, imgH, window_R, search_R, Min_corr, Min_error, dev_mean_cur, stop_g, max_iter, cross, interp);
//	Get_icgn_float_backtrack << <gridSize, blockSize >> > (Image_ref_data, Image_cur_data, Hess_ref_data, Bic_ref_data, Bic_cur_data,
//		Image_result_data, imgW, imgH, window_R, search_R, Min_corr, Min_error, dev_mean_cur, stop_g, max_iter, cross, interp);
//
//	HANDLE_ERROR(cudaMemcpy(Img_result, Image_result_data, sizeof(DIC_Result_2D_struct) * imgH * imgW, cudaMemcpyDeviceToHost));
//
//	cudaFree(dev_mean_cur);
//	cudaFree(Image_ref_data);
//	cudaFree(Image_cur_data);
//	cudaFree(Hess_ref_data);
//	cudaFree(Bic_ref_data);
//	cudaFree(Bic_cur_data);
//	cudaFree(Image_result_data);
//
//	return true;
//}

//extern "C" bool Get_Mean_float(float* Img, Mean_struct * mean_matrix, int imgW, int imgH,
//	int window_R, int Step_Length, Window_Cross_type cross)
//{
//	dim3 blockSize(128);
//	dim3 gridSize((imgH * imgW + blockSize.x - 1) / blockSize.x);
//
//	float* Image_data;
//	HANDLE_ERROR(cudaMalloc((void**)&Image_data, sizeof(float) * imgH * imgW));
//	HANDLE_ERROR(cudaMemcpy(Image_data, Img, sizeof(float) * imgH * imgW, cudaMemcpyHostToDevice));
//
//	Mean_struct* dev_mean;
//	HANDLE_ERROR(cudaMalloc((void**)&dev_mean, sizeof(Mean_struct) * imgW * imgH));
//
//	Get_mean_float << <gridSize, blockSize >> > (Image_data, dev_mean, imgW, imgH, window_R, Step_Length, cross);
//
//	HANDLE_ERROR(cudaMemcpy(mean_matrix, dev_mean, sizeof(Mean_struct) * imgH * imgW, cudaMemcpyDeviceToHost));
//
//	cudaFree(dev_mean);
//	cudaFree(Image_data);
//	return true;
//}
__global__ void Get_hess_float(float* img_mat, InterpCoef_struct* bic_matrix, Hess_struct* hess_matrix, Pixel_2D_struct_forHess* index, int wid, int hei
	, int window_R, Window_Cross_type cross)
{
	int tid = blockIdx.x * blockDim.x + threadIdx.x;
	if (tid >= Mem_Pool_Size)
	{
		return;
	}
	if (!index[tid].valid)
	{
		return;
	}
	int j = index[tid].y;
	int i = index[tid].x;
	if (j < 0 || i < 0 || j >= (wid) || i >= (hei))
	{
		return;
	}
	for (int p = 0; p < 6; p++)
	{
		for (int q = 0; q < 6; q++)
		{
			hess_matrix[tid].Hess_mat(p, q) = 0;
		}
	}
	hess_matrix[tid].mean_val = NAN;
	hess_matrix[tid].dev_val = NAN;
	hess_matrix[tid].valid = false;

	if ((j < window_R) || (i < window_R) || (j >= (wid - window_R - 1)) || (i >= (hei - window_R - 1)))
	{
		return;
	}
	float mean_value = 0;
	float Num_weight = 0;
	int dual_Rs = window_R * 2 + 1;
	int dual_R = window_R * window_R;

	float delta_x = 0, delta_y = 0;

	for (int pp = i - window_R; pp < i + window_R + 1; ++pp)
	{
		for (int qq = j - window_R; qq < j + window_R + 1; ++qq)
		{
			if (cross == Window_Cross_type::Circle_type)
			{
				if (((pp - i) * (pp - i) + (qq - j) * (qq - j)) <= dual_R)
				{
					Num_weight += 1.0;
					mean_value += img_mat[pp + qq * hei];
				}
			}
			if (cross == Window_Cross_type::Square_type)
			{
				Num_weight += 1.0;
				mean_value += img_mat[pp + qq * hei];
			}
		}
	}
	mean_value /= Num_weight;
	hess_matrix[tid].mean_val = mean_value;
	float dev_value = 0;
	for (int pp = i - window_R; pp < i + window_R + 1; ++pp)
	{
		for (int qq = j - window_R; qq < j + window_R + 1; ++qq)
		{
			if (cross == Window_Cross_type::Circle_type)
			{
				if (((pp - i) * (pp - i) + (qq - j) * (qq - j)) <= dual_R)
				{
					dev_value += powf(img_mat[pp + qq * hei] - mean_value, 2);
				}
			}
			if (cross == Window_Cross_type::Square_type)
			{
				dev_value += powf(img_mat[pp + qq * hei] - mean_value, 2);
			}
		}
	}
	if (dev_value == 0)
	{
		return;
	}
	dev_value = 1.0 / sqrt(dev_value);
	hess_matrix[tid].dev_val = dev_value;
	float dv, du, dvp1, dup1, dvp2, dup2;

	for (int pp = i - window_R; pp < i + window_R + 1; ++pp)
	{
		for (int qq = j - window_R; qq < j + window_R + 1; ++qq)
		{
			if (cross == Window_Cross_type::Circle_type)
			{
				if (((pp - i) * (pp - i) + (qq - j) * (qq - j)) <= dual_R)
				{
					delta_x = pp - i;
					delta_y = qq - j;
					int tid_self = pp * wid + qq;
					dv = bic_matrix[tid_self].InterpCoef_mat(1, 0);
					du = bic_matrix[tid_self].InterpCoef_mat(0, 1);
					dvp1 = dv * delta_x;
					dvp2 = dv * delta_y;
					dup1 = du * delta_x;
					dup2 = du * delta_y;
					hess_matrix[tid].Hess_mat(0, 0) += dv * dv;
					hess_matrix[tid].Hess_mat(1, 0) += dv * du;
					hess_matrix[tid].Hess_mat(2, 0) += dv * dvp1;
					hess_matrix[tid].Hess_mat(3, 0) += dv * dvp2;
					hess_matrix[tid].Hess_mat(4, 0) += dv * dup1;
					hess_matrix[tid].Hess_mat(5, 0) += dv * dup2;

					hess_matrix[tid].Hess_mat(1, 1) += du * du;
					hess_matrix[tid].Hess_mat(2, 1) += du * dvp1;
					hess_matrix[tid].Hess_mat(3, 1) += du * dvp2;
					hess_matrix[tid].Hess_mat(4, 1) += du * dup1;
					hess_matrix[tid].Hess_mat(5, 1) += du * dup2;

					hess_matrix[tid].Hess_mat(2, 2) += dvp1 * dvp1;
					hess_matrix[tid].Hess_mat(3, 2) += dvp1 * dvp2;
					hess_matrix[tid].Hess_mat(4, 2) += dvp1 * dup1;
					hess_matrix[tid].Hess_mat(5, 2) += dvp1 * dup2;

					hess_matrix[tid].Hess_mat(3, 3) += dvp2 * dvp2;
					hess_matrix[tid].Hess_mat(4, 3) += dvp2 * dup1;
					hess_matrix[tid].Hess_mat(5, 3) += dvp2 * dup2;

					hess_matrix[tid].Hess_mat(4, 4) += dup1 * dup1;
					hess_matrix[tid].Hess_mat(5, 4) += dup1 * dup2;

					hess_matrix[tid].Hess_mat(5, 5) += dup2 * dup2;
				}
			}
			if (cross == Window_Cross_type::Square_type)
			{
				delta_x = pp - i;
				delta_y = qq - j;
				int tid_self = pp * wid + qq;
				dv = bic_matrix[tid_self].InterpCoef_mat(1, 0);
				du = bic_matrix[tid_self].InterpCoef_mat(0, 1);
				dvp1 = dv * delta_x;
				dvp2 = dv * delta_y;
				dup1 = du * delta_x;
				dup2 = du * delta_y;
				hess_matrix[tid].Hess_mat(0, 0) += dv * dv;
				hess_matrix[tid].Hess_mat(1, 0) += dv * du;
				hess_matrix[tid].Hess_mat(2, 0) += dv * dvp1;
				hess_matrix[tid].Hess_mat(3, 0) += dv * dvp2;
				hess_matrix[tid].Hess_mat(4, 0) += dv * dup1;
				hess_matrix[tid].Hess_mat(5, 0) += dv * dup2;

				hess_matrix[tid].Hess_mat(1, 1) += du * du;
				hess_matrix[tid].Hess_mat(2, 1) += du * dvp1;
				hess_matrix[tid].Hess_mat(3, 1) += du * dvp2;
				hess_matrix[tid].Hess_mat(4, 1) += du * dup1;
				hess_matrix[tid].Hess_mat(5, 1) += du * dup2;

				hess_matrix[tid].Hess_mat(2, 2) += dvp1 * dvp1;
				hess_matrix[tid].Hess_mat(3, 2) += dvp1 * dvp2;
				hess_matrix[tid].Hess_mat(4, 2) += dvp1 * dup1;
				hess_matrix[tid].Hess_mat(5, 2) += dvp1 * dup2;

				hess_matrix[tid].Hess_mat(3, 3) += dvp2 * dvp2;
				hess_matrix[tid].Hess_mat(4, 3) += dvp2 * dup1;
				hess_matrix[tid].Hess_mat(5, 3) += dvp2 * dup2;

				hess_matrix[tid].Hess_mat(4, 4) += dup1 * dup1;
				hess_matrix[tid].Hess_mat(5, 4) += dup1 * dup2;

				hess_matrix[tid].Hess_mat(5, 5) += dup2 * dup2;
			}
		}
	}
	for (int pp = 0; pp < 6; ++pp)
	{
		for (int qq = 0; qq <= pp; ++qq)
		{
			hess_matrix[tid].Hess_mat(pp, qq) = hess_matrix[tid].Hess_mat(pp, qq) * 2.0 * dev_value * dev_value;
		}
	}
	for (int pp = 0; pp < 6; ++pp)
	{
		for (int qq = 0; qq < pp; ++qq)
		{
			hess_matrix[tid].Hess_mat(qq, pp) = hess_matrix[tid].Hess_mat(pp, qq);
		}
	}
	float G21, G31, G32, G41, G42, G43, G51, G52, G53, G54, G61, G62, G63, G64, G65;
	float L21, L31, L32, L41, L42, L43, L51, L52, L53, L54, L61, L62, L63, L64, L65;
	float D11, D22, D33, D44, D55, D66;
	D11 = hess_matrix[tid].Hess_mat(0, 0);
	G21 = hess_matrix[tid].Hess_mat(1, 0);
	G31 = hess_matrix[tid].Hess_mat(2, 0);
	G41 = hess_matrix[tid].Hess_mat(3, 0);
	G51 = hess_matrix[tid].Hess_mat(4, 0);
	G61 = hess_matrix[tid].Hess_mat(5, 0);
	L21 = G21 / D11;
	L31 = G31 / D11;
	L41 = G41 / D11;
	L51 = G51 / D11;
	L61 = G61 / D11;
	D22 = hess_matrix[tid].Hess_mat(1, 1) - L21 * G21;
	G32 = hess_matrix[tid].Hess_mat(2, 1) - G31 * L21;
	G42 = hess_matrix[tid].Hess_mat(3, 1) - G41 * L21;
	G52 = hess_matrix[tid].Hess_mat(4, 1) - G51 * L21;
	G62 = hess_matrix[tid].Hess_mat(5, 1) - G61 * L21;
	L32 = G32 / D22;
	L42 = G42 / D22;
	L52 = G52 / D22;
	L62 = G62 / D22;
	D33 = hess_matrix[tid].Hess_mat(2, 2) - L31 * G31 - L32 * G32;
	G43 = hess_matrix[tid].Hess_mat(3, 2) - G41 * L31 - G42 * L32;
	G53 = hess_matrix[tid].Hess_mat(4, 2) - G51 * L31 - G52 * L32;
	G63 = hess_matrix[tid].Hess_mat(5, 2) - G61 * L31 - G62 * L32;
	L43 = G43 / D33;
	L53 = G53 / D33;
	L63 = G63 / D33;
	D44 = hess_matrix[tid].Hess_mat(3, 3) - L41 * G41 - L42 * G42 - L43 * G43;
	G54 = hess_matrix[tid].Hess_mat(4, 3) - G51 * L41 - G52 * L42 - G53 * L43;
	G64 = hess_matrix[tid].Hess_mat(5, 3) - G61 * L41 - G62 * L42 - G63 * L43;
	L54 = G54 / D44;
	L64 = G64 / D44;
	D55 = hess_matrix[tid].Hess_mat(4, 4) - L51 * G51 - L52 * G52 - L53 * G53 - L54 * G54;
	G65 = hess_matrix[tid].Hess_mat(5, 4) - G61 * L51 - G62 * L52 - G63 * L53 - G64 * L54;
	L65 = G65 / D55;
	D66 = hess_matrix[tid].Hess_mat(5, 5) - L61 * G61 - L62 * G62 - L63 * G63 - L64 * G64 - L65 * G65;
	float IL21, IL31, IL32, IL41, IL42, IL43, IL51, IL52, IL53, IL54, IL61, IL62, IL63, IL64, IL65;
	IL21 = -(L21);

	IL31 = -(L31 +  L32 * IL21);
	IL32 = -(L32);

	IL41 = -(L41 + L42 * IL21 + L43 * IL31);
	IL42 = -(L42 + L43 * IL32);
	IL43 = -(L43);

	IL51 = -(L51 + L52 * IL21 + L53 * IL31 + L54 * IL41);
	IL52 = -(L52 + L53 * IL32 + L54 * IL42);
	IL53 = -(L53 + L54 * IL43 );
	IL54 = -(L54);

	IL61 = -(L61 + L62 * IL21 + L63 * IL31 + L64 * IL41 + L65 * IL51);
	IL62 = -(L62 + L63 * IL32 + L64 * IL42 + L65 * IL52);
	IL63 = -(L63 + L64 * IL43 + L65 * IL53);
	IL64 = -(L64 + L65 * IL54);
	IL65 = -(L65);


	float IG11, IG12, IG13, IG14, IG15, IG16;
	float IG22, IG23, IG24, IG25, IG26;
	float IG33, IG34, IG35, IG36;
	float IG44, IG45, IG46;
	float IG55, IG56;
	float IG66;
	IG11 = 1 / D11; IG12 = IL21 / D22; IG13 = IL31 / D33; IG14 = IL41 / D44; IG15 = IL51 / D55; IG16 = IL61 / D66;
	IG22 = 1 / D22; IG23 = IL32 / D33; IG24 = IL42 / D44; IG25 = IL52 / D55; IG26 = IL62 / D66;
	IG33 = 1 / D33; IG34 = IL43 / D44; IG35 = IL53 / D55; IG36 = IL63 / D66;
	IG44 = 1 / D44; IG45 = IL54 / D55; IG46 = IL64 / D66;
	IG55 = 1 / D55; IG56 = IL65 / D66;
	IG66 = 1 / D66;
	hess_matrix[tid].Hess_mat_inv(0, 0) = IG11 + IG12 * IL21 + IG13 * IL31 + IG14 * IL41 + IG15 * IL51 + IG16 * IL61;
	hess_matrix[tid].Hess_mat_inv(1, 0) = IG22 * IL21 + IG23 * IL31 + IG24 * IL41 + IG25 * IL51 + IG26 * IL61;
	hess_matrix[tid].Hess_mat_inv(1, 1) = IG22 + IG23 * IL32 + IG24 * IL42 + IG25 * IL52 + IG26 * IL62;
	hess_matrix[tid].Hess_mat_inv(2, 0) = IG33 * IL31 + IG34 * IL41 + IG35 * IL51 + IG36 * IL61;
	hess_matrix[tid].Hess_mat_inv(2, 1) = IG33 * IL32 + IG34 * IL42 + IG35 * IL52 + IG36 * IL62;
	hess_matrix[tid].Hess_mat_inv(2, 2) = IG33 + IG34 * IL43 + IG35 * IL53 + IG36 * IL63;
	hess_matrix[tid].Hess_mat_inv(3, 0) = IG44 * IL41 + IG45 * IL51 + IG46 * IL61;
	hess_matrix[tid].Hess_mat_inv(3, 1) = IG44 * IL42 + IG45 * IL52 + IG46 * IL62;
	hess_matrix[tid].Hess_mat_inv(3, 2) = IG44 * IL43 + IG45 * IL53 + IG46 * IL63;
	hess_matrix[tid].Hess_mat_inv(3, 3) = IG44 + IG45 * IL54 + IG46 * IL64;
	hess_matrix[tid].Hess_mat_inv(4, 0) = IG55 * IL51 + IG56 * IL61;
	hess_matrix[tid].Hess_mat_inv(4, 1) = IG55 * IL52 + IG56 * IL62;
	hess_matrix[tid].Hess_mat_inv(4, 2) = IG55 * IL53 + IG56 * IL63;
	hess_matrix[tid].Hess_mat_inv(4, 3) = IG55 * IL54 + IG56 * IL64;
	hess_matrix[tid].Hess_mat_inv(4, 4) = IG55 + IG56 * IL65;
	hess_matrix[tid].Hess_mat_inv(5, 0) = IG66 * IL61;
	hess_matrix[tid].Hess_mat_inv(5, 1) = IG66 * IL62;
	hess_matrix[tid].Hess_mat_inv(5, 2) = IG66 * IL63;
	hess_matrix[tid].Hess_mat_inv(5, 3) = IG66 * IL64;
	hess_matrix[tid].Hess_mat_inv(5, 4) = IG66 * IL65;
	hess_matrix[tid].Hess_mat_inv(5, 5) = IG66;
	for (int ii = 0; ii < 6; ii++)
	{
		for (int jj = ii+1; jj < 6; jj++)
		{
			hess_matrix[tid].Hess_mat_inv(ii, jj) = hess_matrix[tid].Hess_mat_inv(jj, ii);
		}
	}
	hess_matrix[tid].valid = true;
}
__global__ void Get_hess2_float(float* img_mat, InterpCoef_struct* bic_matrix, Hess_struct2* hess_matrix, Pixel_2D_struct_forHess* index, int wid, int hei
	, int window_R, Window_Cross_type cross)
{
	int tid = blockIdx.x * blockDim.x + threadIdx.x;
	if (tid >= Mem_Pool_Size)
	{
		return;
	}
	if (!index[tid].valid)
	{
		return;
	}
	int j = index[tid].y;
	int i = index[tid].x;
	if (j < 0 || i < 0 || j >= (wid) || i >= (hei))
	{
		return;
	}
	for (int p = 0; p < 12; p++)
	{
		for (int q = 0; q < 12; q++)
		{
			hess_matrix[tid].Hess_mat(p, q) = 0;
		}
	}
	hess_matrix[tid].mean_val = NAN;
	hess_matrix[tid].dev_val = NAN;
	hess_matrix[tid].valid = false;

	if ((j < window_R) || (i < window_R) || (j >= (wid - window_R - 1)) || (i >= (hei - window_R - 1)))
	{
		return;
	}
	float mean_value = 0;
	float Num_weight = 0;
	int dual_Rs = window_R * 2 + 1;
	int dual_R = window_R * window_R;

	float delta_x = 0, delta_y = 0;

	for (int pp = i - window_R; pp < i + window_R + 1; ++pp)
	{
		for (int qq = j - window_R; qq < j + window_R + 1; ++qq)
		{
			if (cross == Window_Cross_type::Circle_type)
			{
				if (((pp - i) * (pp - i) + (qq - j) * (qq - j)) <= dual_R)
				{
					Num_weight += 1.0;
					mean_value += img_mat[pp + qq * hei];
				}
			}
			if (cross == Window_Cross_type::Square_type)
			{
				Num_weight += 1.0;
				mean_value += img_mat[pp + qq * hei];
			}
		}
	}
	mean_value /= Num_weight;
	hess_matrix[tid].mean_val = mean_value;
	float dev_value = 0;
	for (int pp = i - window_R; pp < i + window_R + 1; ++pp)
	{
		for (int qq = j - window_R; qq < j + window_R + 1; ++qq)
		{
			if (cross == Window_Cross_type::Circle_type)
			{
				if (((pp - i) * (pp - i) + (qq - j) * (qq - j)) <= dual_R)
				{
					dev_value += powf(img_mat[pp + qq * hei] - mean_value, 2);
				}
			}
			if (cross == Window_Cross_type::Square_type)
			{
				dev_value += powf(img_mat[pp + qq * hei] - mean_value, 2);
			}
		}
	}
	if (dev_value == 0)
	{
		return;
	}
	dev_value = 1.0 / sqrt(dev_value);
	hess_matrix[tid].dev_val = dev_value;
	float dv, du, dvp1, dup1, dvp2, dup2;
	float dvp3, dup3, dvp4, dup4;
	float dvp5, dup5, dvp6, dup6;

	for (int pp = i - window_R; pp < i + window_R + 1; ++pp)
	{
		for (int qq = j - window_R; qq < j + window_R + 1; ++qq)
		{
			if (cross == Window_Cross_type::Circle_type)
			{
				if (((pp - i) * (pp - i) + (qq - j) * (qq - j)) <= dual_R)
				{
					delta_x = pp - i;
					delta_y = qq - j;
					int tid_self = pp * wid + qq;
					dv = bic_matrix[tid_self].InterpCoef_mat(1, 0);
					du = bic_matrix[tid_self].InterpCoef_mat(0, 1);
					dvp1 = dv * delta_x;
					dvp2 = dv * delta_y;
					dvp3 = dvp1 * delta_x * 0.5;
					dvp4 = dvp1 * delta_y;
					dvp5 = dvp2 * delta_y * 0.5;

					dup1 = du * delta_x;
					dup2 = du * delta_y;
					dup3 = dup1 * delta_x * 0.5;
					dup4 = dup1 * delta_y;
					dup5 = dup2 * delta_y * 0.5;
					hess_matrix[tid].Hess_mat(0, 0) += dv * dv;
					hess_matrix[tid].Hess_mat(1, 0) += dv * du;
					hess_matrix[tid].Hess_mat(2, 0) += dv * dvp1;
					hess_matrix[tid].Hess_mat(3, 0) += dv * dvp2;
					hess_matrix[tid].Hess_mat(4, 0) += dv * dvp3;
					hess_matrix[tid].Hess_mat(5, 0) += dv * dvp4;
					hess_matrix[tid].Hess_mat(6, 0) += dv * dvp5;
					hess_matrix[tid].Hess_mat(7, 0) += dv * dup1;
					hess_matrix[tid].Hess_mat(8, 0) += dv * dup2;
					hess_matrix[tid].Hess_mat(9, 0) += dv * dup3;
					hess_matrix[tid].Hess_mat(10, 0) += dv * dup4;
					hess_matrix[tid].Hess_mat(11, 0) += dv * dup5;

					hess_matrix[tid].Hess_mat(1, 1) += du * du;
					hess_matrix[tid].Hess_mat(2, 1) += du * dvp1;
					hess_matrix[tid].Hess_mat(3, 1) += du * dvp2;
					hess_matrix[tid].Hess_mat(4, 1) += du * dvp3;
					hess_matrix[tid].Hess_mat(5, 1) += du * dvp4;
					hess_matrix[tid].Hess_mat(6, 1) += du * dvp5;
					hess_matrix[tid].Hess_mat(7, 1) += du * dup1;
					hess_matrix[tid].Hess_mat(8, 1) += du * dup2;
					hess_matrix[tid].Hess_mat(9, 1) += du * dup3;
					hess_matrix[tid].Hess_mat(10, 1) += du * dup4;
					hess_matrix[tid].Hess_mat(11, 1) += du * dup5;

					hess_matrix[tid].Hess_mat(2, 2) += dvp1 * dvp1;
					hess_matrix[tid].Hess_mat(3, 2) += dvp1 * dvp2;
					hess_matrix[tid].Hess_mat(4, 2) += dvp1 * dvp3;
					hess_matrix[tid].Hess_mat(5, 2) += dvp1 * dvp4;
					hess_matrix[tid].Hess_mat(6, 2) += dvp1 * dvp5;
					hess_matrix[tid].Hess_mat(7, 2) += dvp1 * dup1;
					hess_matrix[tid].Hess_mat(8, 2) += dvp1 * dup2;
					hess_matrix[tid].Hess_mat(9, 2) += dvp1 * dup3;
					hess_matrix[tid].Hess_mat(10, 2) += dvp1 * dup4;
					hess_matrix[tid].Hess_mat(11, 2) += dvp1 * dup5;

					hess_matrix[tid].Hess_mat(3, 3) += dvp2 * dvp2;
					hess_matrix[tid].Hess_mat(4, 3) += dvp2 * dvp3;
					hess_matrix[tid].Hess_mat(5, 3) += dvp2 * dvp4;
					hess_matrix[tid].Hess_mat(6, 3) += dvp2 * dvp5;
					hess_matrix[tid].Hess_mat(7, 3) += dvp2 * dup1;
					hess_matrix[tid].Hess_mat(8, 3) += dvp2 * dup2;
					hess_matrix[tid].Hess_mat(9, 3) += dvp2 * dup3;
					hess_matrix[tid].Hess_mat(10, 3) += dvp2 * dup4;
					hess_matrix[tid].Hess_mat(11, 3) += dvp2 * dup5;

					hess_matrix[tid].Hess_mat(4, 4) += dvp3 * dvp3;
					hess_matrix[tid].Hess_mat(5, 4) += dvp3 * dvp4;
					hess_matrix[tid].Hess_mat(6, 4) += dvp3 * dvp5;
					hess_matrix[tid].Hess_mat(7, 4) += dvp3 * dup1;
					hess_matrix[tid].Hess_mat(8, 4) += dvp3 * dup2;
					hess_matrix[tid].Hess_mat(9, 4) += dvp3 * dup3;
					hess_matrix[tid].Hess_mat(10, 4) += dvp3 * dup4;
					hess_matrix[tid].Hess_mat(11, 4) += dvp3 * dup5;

					hess_matrix[tid].Hess_mat(5, 5) += dvp4 * dvp4;
					hess_matrix[tid].Hess_mat(6, 5) += dvp4 * dvp5;
					hess_matrix[tid].Hess_mat(7, 5) += dvp4 * dup1;
					hess_matrix[tid].Hess_mat(8, 5) += dvp4 * dup2;
					hess_matrix[tid].Hess_mat(9, 5) += dvp4 * dup3;
					hess_matrix[tid].Hess_mat(10, 5) += dvp4 * dup4;
					hess_matrix[tid].Hess_mat(11, 5) += dvp4 * dup5;

					hess_matrix[tid].Hess_mat(6, 6) += dvp5 * dvp5;
					hess_matrix[tid].Hess_mat(7, 6) += dvp5 * dup1;
					hess_matrix[tid].Hess_mat(8, 6) += dvp5 * dup2;
					hess_matrix[tid].Hess_mat(9, 6) += dvp5 * dup3;
					hess_matrix[tid].Hess_mat(10, 6) += dvp5 * dup4;
					hess_matrix[tid].Hess_mat(11, 6) += dvp5 * dup5;

					hess_matrix[tid].Hess_mat(7, 7) += dup1 * dup1;
					hess_matrix[tid].Hess_mat(8, 7) += dup1 * dup2;
					hess_matrix[tid].Hess_mat(9, 7) += dup1 * dup3;
					hess_matrix[tid].Hess_mat(10, 7) += dup1 * dup4;
					hess_matrix[tid].Hess_mat(11, 7) += dup1 * dup5;

					hess_matrix[tid].Hess_mat(8, 8) += dup2 * dup2;
					hess_matrix[tid].Hess_mat(9, 8) += dup2 * dup3;
					hess_matrix[tid].Hess_mat(10, 8) += dup2 * dup4;
					hess_matrix[tid].Hess_mat(11, 8) += dup2 * dup5;

					hess_matrix[tid].Hess_mat(9, 9) += dup3 * dup3;
					hess_matrix[tid].Hess_mat(10, 9) += dup3 * dup4;
					hess_matrix[tid].Hess_mat(11, 9) += dup3 * dup5;

					hess_matrix[tid].Hess_mat(10, 10) += dup4 * dup4;
					hess_matrix[tid].Hess_mat(11, 10) += dup4 * dup5;

					hess_matrix[tid].Hess_mat(11, 11) += dup5 * dup5;
				}
			}
			if (cross == Window_Cross_type::Square_type)
			{
				delta_x = pp - i;
				delta_y = qq - j;
				int tid_self = pp * wid + qq;
				dv = bic_matrix[tid_self].InterpCoef_mat(1, 0);
				du = bic_matrix[tid_self].InterpCoef_mat(0, 1);
				dvp1 = dv * delta_x;
				dvp2 = dv * delta_y;
				dvp3 = dvp1 * delta_x * 0.5;
				dvp4 = dvp1 * delta_y;
				dvp5 = dvp2 * delta_y * 0.5;

				dup1 = du * delta_x;
				dup2 = du * delta_y;
				dup3 = dup1 * delta_x * 0.5;
				dup4 = dup1 * delta_y;
				dup5 = dup2 * delta_y * 0.5;
				hess_matrix[tid].Hess_mat(0, 0) += dv * dv;
				hess_matrix[tid].Hess_mat(1, 0) += dv * du;
				hess_matrix[tid].Hess_mat(2, 0) += dv * dvp1;
				hess_matrix[tid].Hess_mat(3, 0) += dv * dvp2;
				hess_matrix[tid].Hess_mat(4, 0) += dv * dvp3;
				hess_matrix[tid].Hess_mat(5, 0) += dv * dvp4;
				hess_matrix[tid].Hess_mat(6, 0) += dv * dvp5;
				hess_matrix[tid].Hess_mat(7, 0) += dv * dup1;
				hess_matrix[tid].Hess_mat(8, 0) += dv * dup2;
				hess_matrix[tid].Hess_mat(9, 0) += dv * dup3;
				hess_matrix[tid].Hess_mat(10, 0) += dv * dup4;
				hess_matrix[tid].Hess_mat(11, 0) += dv * dup5;

				hess_matrix[tid].Hess_mat(1, 1) += du * du;
				hess_matrix[tid].Hess_mat(2, 1) += du * dvp1;
				hess_matrix[tid].Hess_mat(3, 1) += du * dvp2;
				hess_matrix[tid].Hess_mat(4, 1) += du * dvp3;
				hess_matrix[tid].Hess_mat(5, 1) += du * dvp4;
				hess_matrix[tid].Hess_mat(6, 1) += du * dvp5;
				hess_matrix[tid].Hess_mat(7, 1) += du * dup1;
				hess_matrix[tid].Hess_mat(8, 1) += du * dup2;
				hess_matrix[tid].Hess_mat(9, 1) += du * dup3;
				hess_matrix[tid].Hess_mat(10, 1) += du * dup4;
				hess_matrix[tid].Hess_mat(11, 1) += du * dup5;

				hess_matrix[tid].Hess_mat(2, 2) += dvp1 * dvp1;
				hess_matrix[tid].Hess_mat(3, 2) += dvp1 * dvp2;
				hess_matrix[tid].Hess_mat(4, 2) += dvp1 * dvp3;
				hess_matrix[tid].Hess_mat(5, 2) += dvp1 * dvp4;
				hess_matrix[tid].Hess_mat(6, 2) += dvp1 * dvp5;
				hess_matrix[tid].Hess_mat(7, 2) += dvp1 * dup1;
				hess_matrix[tid].Hess_mat(8, 2) += dvp1 * dup2;
				hess_matrix[tid].Hess_mat(9, 2) += dvp1 * dup3;
				hess_matrix[tid].Hess_mat(10, 2) += dvp1 * dup4;
				hess_matrix[tid].Hess_mat(11, 2) += dvp1 * dup5;

				hess_matrix[tid].Hess_mat(3, 3) += dvp2 * dvp2;
				hess_matrix[tid].Hess_mat(4, 3) += dvp2 * dvp3;
				hess_matrix[tid].Hess_mat(5, 3) += dvp2 * dvp4;
				hess_matrix[tid].Hess_mat(6, 3) += dvp2 * dvp5;
				hess_matrix[tid].Hess_mat(7, 3) += dvp2 * dup1;
				hess_matrix[tid].Hess_mat(8, 3) += dvp2 * dup2;
				hess_matrix[tid].Hess_mat(9, 3) += dvp2 * dup3;
				hess_matrix[tid].Hess_mat(10, 3) += dvp2 * dup4;
				hess_matrix[tid].Hess_mat(11, 3) += dvp2 * dup5;

				hess_matrix[tid].Hess_mat(4, 4) += dvp3 * dvp3;
				hess_matrix[tid].Hess_mat(5, 4) += dvp3 * dvp4;
				hess_matrix[tid].Hess_mat(6, 4) += dvp3 * dvp5;
				hess_matrix[tid].Hess_mat(7, 4) += dvp3 * dup1;
				hess_matrix[tid].Hess_mat(8, 4) += dvp3 * dup2;
				hess_matrix[tid].Hess_mat(9, 4) += dvp3 * dup3;
				hess_matrix[tid].Hess_mat(10, 4) += dvp3 * dup4;
				hess_matrix[tid].Hess_mat(11, 4) += dvp3 * dup5;

				hess_matrix[tid].Hess_mat(5, 5) += dvp4 * dvp4;
				hess_matrix[tid].Hess_mat(6, 5) += dvp4 * dvp5;
				hess_matrix[tid].Hess_mat(7, 5) += dvp4 * dup1;
				hess_matrix[tid].Hess_mat(8, 5) += dvp4 * dup2;
				hess_matrix[tid].Hess_mat(9, 5) += dvp4 * dup3;
				hess_matrix[tid].Hess_mat(10, 5) += dvp4 * dup4;
				hess_matrix[tid].Hess_mat(11, 5) += dvp4 * dup5;

				hess_matrix[tid].Hess_mat(6, 6) += dvp5 * dvp5;
				hess_matrix[tid].Hess_mat(7, 6) += dvp5 * dup1;
				hess_matrix[tid].Hess_mat(8, 6) += dvp5 * dup2;
				hess_matrix[tid].Hess_mat(9, 6) += dvp5 * dup3;
				hess_matrix[tid].Hess_mat(10, 6) += dvp5 * dup4;
				hess_matrix[tid].Hess_mat(11, 6) += dvp5 * dup5;

				hess_matrix[tid].Hess_mat(7, 7) += dup1 * dup1;
				hess_matrix[tid].Hess_mat(8, 7) += dup1 * dup2;
				hess_matrix[tid].Hess_mat(9, 7) += dup1 * dup3;
				hess_matrix[tid].Hess_mat(10, 7) += dup1 * dup4;
				hess_matrix[tid].Hess_mat(11, 7) += dup1 * dup5;

				hess_matrix[tid].Hess_mat(8, 8) += dup2 * dup2;
				hess_matrix[tid].Hess_mat(9, 8) += dup2 * dup3;
				hess_matrix[tid].Hess_mat(10, 8) += dup2 * dup4;
				hess_matrix[tid].Hess_mat(11, 8) += dup2 * dup5;

				hess_matrix[tid].Hess_mat(9, 9) += dup3 * dup3;
				hess_matrix[tid].Hess_mat(10, 9) += dup3 * dup4;
				hess_matrix[tid].Hess_mat(11, 9) += dup3 * dup5;

				hess_matrix[tid].Hess_mat(10, 10) += dup4 * dup4;
				hess_matrix[tid].Hess_mat(11, 10) += dup4 * dup5;

				hess_matrix[tid].Hess_mat(11, 11) += dup5 * dup5;
			}
		}
	}
	for (int pp = 0; pp < 12; ++pp)
	{
		for (int qq = 0; qq <= pp; ++qq)
		{
			hess_matrix[tid].Hess_mat(pp, qq) = hess_matrix[tid].Hess_mat(pp, qq) * 2.0 * dev_value * dev_value;
		}
	}
	for (int pp = 0; pp < 12; ++pp)
	{
		for (int qq = 0; qq < pp; ++qq)
		{
			hess_matrix[tid].Hess_mat(qq, pp) = hess_matrix[tid].Hess_mat(pp, qq);
		}
	}
	float G1_1, G2_1, G3_1, G4_1, G5_1, G6_1, G7_1, G8_1, G9_1, G10_1, G11_1, G12_1;
	float G2_2, G3_2, G4_2, G5_2, G6_2, G7_2, G8_2, G9_2, G10_2, G11_2, G12_2;
	float G3_3, G4_3, G5_3, G6_3, G7_3, G8_3, G9_3, G10_3, G11_3, G12_3;
	float G4_4, G5_4, G6_4, G7_4, G8_4, G9_4, G10_4, G11_4, G12_4;
	float G5_5, G6_5, G7_5, G8_5, G9_5, G10_5, G11_5, G12_5;
	float G6_6, G7_6, G8_6, G9_6, G10_6, G11_6, G12_6;
	float G7_7, G8_7, G9_7, G10_7, G11_7, G12_7;
	float G8_8, G9_8, G10_8, G11_8, G12_8;
	float G9_9, G10_9, G11_9, G12_9;
	float G10_10, G11_10, G12_10;
	float G11_11, G12_11;
	float G12_12;

	float L2_1, L3_1, L3_2, L4_1, L4_2, L4_3, L5_1, L5_2, L5_3, L5_4;
	float L6_1, L6_2, L6_3, L6_4, L6_5, L7_1, L7_2, L7_3, L7_4, L7_5, L7_6;
	float L8_1, L8_2, L8_3, L8_4, L8_5, L8_6, L8_7, L9_1, L9_2, L9_3, L9_4, L9_5, L9_6, L9_7, L9_8;
	float L10_1, L10_2, L10_3, L10_4, L10_5, L10_6, L10_7, L10_8, L10_9;
	float L11_1, L11_2, L11_3, L11_4, L11_5, L11_6, L11_7, L11_8, L11_9, L11_10;
	float L12_1, L12_2, L12_3, L12_4, L12_5, L12_6, L12_7, L12_8, L12_9, L12_10, L12_11;

	float D1_1, D2_2, D3_3, D4_4, D5_5, D6_6, D7_7, D8_8, D9_9, D10_10, D11_11, D12_12;

	// Step 2: Initialize first diagonal element
	D1_1 = hess_matrix[tid].Hess_mat(0, 0);

	// Step 3: Compute first column of L (Lx_1) and update Gx_1
	G2_1 = hess_matrix[tid].Hess_mat(1, 0);
	G3_1 = hess_matrix[tid].Hess_mat(2, 0);
	G4_1 = hess_matrix[tid].Hess_mat(3, 0);
	G5_1 = hess_matrix[tid].Hess_mat(4, 0);
	G6_1 = hess_matrix[tid].Hess_mat(5, 0);
	G7_1 = hess_matrix[tid].Hess_mat(6, 0);
	G8_1 = hess_matrix[tid].Hess_mat(7, 0);
	G9_1 = hess_matrix[tid].Hess_mat(8, 0);
	G10_1 = hess_matrix[tid].Hess_mat(9, 0);
	G11_1 = hess_matrix[tid].Hess_mat(10, 0);
	G12_1 = hess_matrix[tid].Hess_mat(11, 0);

	L2_1 = G2_1 / D1_1;
	L3_1 = G3_1 / D1_1;
	L4_1 = G4_1 / D1_1;
	L5_1 = G5_1 / D1_1;
	L6_1 = G6_1 / D1_1;
	L7_1 = G7_1 / D1_1;
	L8_1 = G8_1 / D1_1;
	L9_1 = G9_1 / D1_1;
	L10_1 = G10_1 / D1_1;
	L11_1 = G11_1 / D1_1;
	L12_1 = G12_1 / D1_1;

	// Step 4: Compute D2_2 and update second column
	D2_2 = hess_matrix[tid].Hess_mat(1, 1) - L2_1 * G2_1;
	G3_2 = hess_matrix[tid].Hess_mat(2, 1) - G3_1 * L2_1;
	G4_2 = hess_matrix[tid].Hess_mat(3, 1) - G4_1 * L2_1;
	G5_2 = hess_matrix[tid].Hess_mat(4, 1) - G5_1 * L2_1;
	G6_2 = hess_matrix[tid].Hess_mat(5, 1) - G6_1 * L2_1;
	G7_2 = hess_matrix[tid].Hess_mat(6, 1) - G7_1 * L2_1;
	G8_2 = hess_matrix[tid].Hess_mat(7, 1) - G8_1 * L2_1;
	G9_2 = hess_matrix[tid].Hess_mat(8, 1) - G9_1 * L2_1;
	G10_2 = hess_matrix[tid].Hess_mat(9, 1) - G10_1 * L2_1;
	G11_2 = hess_matrix[tid].Hess_mat(10, 1) - G11_1 * L2_1;
	G12_2 = hess_matrix[tid].Hess_mat(11, 1) - G12_1 * L2_1;

	L3_2 = G3_2 / D2_2;
	L4_2 = G4_2 / D2_2;
	L5_2 = G5_2 / D2_2;
	L6_2 = G6_2 / D2_2;
	L7_2 = G7_2 / D2_2;
	L8_2 = G8_2 / D2_2;
	L9_2 = G9_2 / D2_2;
	L10_2 = G10_2 / D2_2;
	L11_2 = G11_2 / D2_2;
	L12_2 = G12_2 / D2_2;

	D3_3 = hess_matrix[tid].Hess_mat(2, 2) - L3_1 * G3_1 - L3_2 * G3_2;
	G4_3 = hess_matrix[tid].Hess_mat(3, 2) - G4_1 * L3_1 - G4_2 * L3_2;
	G5_3 = hess_matrix[tid].Hess_mat(4, 2) - G5_1 * L3_1 - G5_2 * L3_2;
	G6_3 = hess_matrix[tid].Hess_mat(5, 2) - G6_1 * L3_1 - G6_2 * L3_2;
	G7_3 = hess_matrix[tid].Hess_mat(6, 2) - G7_1 * L3_1 - G7_2 * L3_2;
	G8_3 = hess_matrix[tid].Hess_mat(7, 2) - G8_1 * L3_1 - G8_2 * L3_2;
	G9_3 = hess_matrix[tid].Hess_mat(8, 2) - G9_1 * L3_1 - G9_2 * L3_2;
	G10_3 = hess_matrix[tid].Hess_mat(9, 2) - G10_1 * L3_1 - G10_2 * L3_2;
	G11_3 = hess_matrix[tid].Hess_mat(10, 2) - G11_1 * L3_1 - G11_2 * L3_2;
	G12_3 = hess_matrix[tid].Hess_mat(11, 2) - G12_1 * L3_1 - G12_2 * L3_2;

	L4_3 = G4_3 / D3_3;
	L5_3 = G5_3 / D3_3;
	L6_3 = G6_3 / D3_3;
	L7_3 = G7_3 / D3_3;
	L8_3 = G8_3 / D3_3;
	L9_3 = G9_3 / D3_3;
	L10_3 = G10_3 / D3_3;
	L11_3 = G11_3 / D3_3;
	L12_3 = G12_3 / D3_3;

	// Step 6: Compute D4_4 and update fourth column
	D4_4 = hess_matrix[tid].Hess_mat(3, 3) - L4_1 * G4_1 - L4_2 * G4_2 - L4_3 * G4_3;
	G5_4 = hess_matrix[tid].Hess_mat(4, 3) - G5_1 * L4_1 - G5_2 * L4_2 - G5_3 * L4_3;
	G6_4 = hess_matrix[tid].Hess_mat(5, 3) - G6_1 * L4_1 - G6_2 * L4_2 - G6_3 * L4_3;
	G7_4 = hess_matrix[tid].Hess_mat(6, 3) - G7_1 * L4_1 - G7_2 * L4_2 - G7_3 * L4_3;
	G8_4 = hess_matrix[tid].Hess_mat(7, 3) - G8_1 * L4_1 - G8_2 * L4_2 - G8_3 * L4_3;
	G9_4 = hess_matrix[tid].Hess_mat(8, 3) - G9_1 * L4_1 - G9_2 * L4_2 - G9_3 * L4_3;
	G10_4 = hess_matrix[tid].Hess_mat(9, 3) - G10_1 * L4_1 - G10_2 * L4_2 - G10_3 * L4_3;
	G11_4 = hess_matrix[tid].Hess_mat(10, 3) - G11_1 * L4_1 - G11_2 * L4_2 - G11_3 * L4_3;
	G12_4 = hess_matrix[tid].Hess_mat(11, 3) - G12_1 * L4_1 - G12_2 * L4_2 - G12_3 * L4_3;

	L5_4 = G5_4 / D4_4;
	L6_4 = G6_4 / D4_4;
	L7_4 = G7_4 / D4_4;
	L8_4 = G8_4 / D4_4;
	L9_4 = G9_4 / D4_4;
	L10_4 = G10_4 / D4_4;
	L11_4 = G11_4 / D4_4;
	L12_4 = G12_4 / D4_4;

	// Step 7: Compute D5_5 and update fifth column
	D5_5 = hess_matrix[tid].Hess_mat(4, 4) - L5_1 * G5_1 - L5_2 * G5_2 - L5_3 * G5_3 - L5_4 * G5_4;
	G6_5 = hess_matrix[tid].Hess_mat(5, 4) - G6_1 * L5_1 - G6_2 * L5_2 - G6_3 * L5_3 - G6_4 * L5_4;
	G7_5 = hess_matrix[tid].Hess_mat(6, 4) - G7_1 * L5_1 - G7_2 * L5_2 - G7_3 * L5_3 - G7_4 * L5_4;
	G8_5 = hess_matrix[tid].Hess_mat(7, 4) - G8_1 * L5_1 - G8_2 * L5_2 - G8_3 * L5_3 - G8_4 * L5_4;
	G9_5 = hess_matrix[tid].Hess_mat(8, 4) - G9_1 * L5_1 - G9_2 * L5_2 - G9_3 * L5_3 - G9_4 * L5_4;
	G10_5 = hess_matrix[tid].Hess_mat(9, 4) - G10_1 * L5_1 - G10_2 * L5_2 - G10_3 * L5_3 - G10_4 * L5_4;
	G11_5 = hess_matrix[tid].Hess_mat(10, 4) - G11_1 * L5_1 - G11_2 * L5_2 - G11_3 * L5_3 - G11_4 * L5_4;
	G12_5 = hess_matrix[tid].Hess_mat(11, 4) - G12_1 * L5_1 - G12_2 * L5_2 - G12_3 * L5_3 - G12_4 * L5_4;

	L6_5 = G6_5 / D5_5;
	L7_5 = G7_5 / D5_5;
	L8_5 = G8_5 / D5_5;
	L9_5 = G9_5 / D5_5;
	L10_5 = G10_5 / D5_5;
	L11_5 = G11_5 / D5_5;
	L12_5 = G12_5 / D5_5;

	// Step 8: Compute D6_6 and update sixth column
	D6_6 = hess_matrix[tid].Hess_mat(5, 5) - L6_1 * G6_1 - L6_2 * G6_2 - L6_3 * G6_3 - L6_4 * G6_4 - L6_5 * G6_5;
	G7_6 = hess_matrix[tid].Hess_mat(6, 5) - G7_1 * L6_1 - G7_2 * L6_2 - G7_3 * L6_3 - G7_4 * L6_4 - G7_5 * L6_5;
	G8_6 = hess_matrix[tid].Hess_mat(7, 5) - G8_1 * L6_1 - G8_2 * L6_2 - G8_3 * L6_3 - G8_4 * L6_4 - G8_5 * L6_5;
	G9_6 = hess_matrix[tid].Hess_mat(8, 5) - G9_1 * L6_1 - G9_2 * L6_2 - G9_3 * L6_3 - G9_4 * L6_4 - G9_5 * L6_5;
	G10_6 = hess_matrix[tid].Hess_mat(9, 5) - G10_1 * L6_1 - G10_2 * L6_2 - G10_3 * L6_3 - G10_4 * L6_4 - G10_5 * L6_5;
	G11_6 = hess_matrix[tid].Hess_mat(10, 5) - G11_1 * L6_1 - G11_2 * L6_2 - G11_3 * L6_3 - G11_4 * L6_4 - G11_5 * L6_5;
	G12_6 = hess_matrix[tid].Hess_mat(11, 5) - G12_1 * L6_1 - G12_2 * L6_2 - G12_3 * L6_3 - G12_4 * L6_4 - G12_5 * L6_5;

	L7_6 = G7_6 / D6_6;
	L8_6 = G8_6 / D6_6;
	L9_6 = G9_6 / D6_6;
	L10_6 = G10_6 / D6_6;
	L11_6 = G11_6 / D6_6;
	L12_6 = G12_6 / D6_6;
	D7_7 = hess_matrix[tid].Hess_mat(6, 6) - L7_1 * G7_1 - L7_2 * G7_2 - L7_3 * G7_3 - L7_4 * G7_4 - L7_5 * G7_5 - L7_6 * G7_6;
	G8_7 = hess_matrix[tid].Hess_mat(7, 6) - G8_1 * L7_1 - G8_2 * L7_2 - G8_3 * L7_3 - G8_4 * L7_4 - G8_5 * L7_5 - G8_6 * L7_6;
	G9_7 = hess_matrix[tid].Hess_mat(8, 6) - G9_1 * L7_1 - G9_2 * L7_2 - G9_3 * L7_3 - G9_4 * L7_4 - G9_5 * L7_5 - G9_6 * L7_6;
	G10_7 = hess_matrix[tid].Hess_mat(9, 6) - G10_1 * L7_1 - G10_2 * L7_2 - G10_3 * L7_3 - G10_4 * L7_4 - G10_5 * L7_5 - G10_6 * L7_6;
	G11_7 = hess_matrix[tid].Hess_mat(10, 6) - G11_1 * L7_1 - G11_2 * L7_2 - G11_3 * L7_3 - G11_4 * L7_4 - G11_5 * L7_5 - G11_6 * L7_6;
	G12_7 = hess_matrix[tid].Hess_mat(11, 6) - G12_1 * L7_1 - G12_2 * L7_2 - G12_3 * L7_3 - G12_4 * L7_4 - G12_5 * L7_5 - G12_6 * L7_6;

	L8_7 = G8_7 / D7_7;
	L9_7 = G9_7 / D7_7;
	L10_7 = G10_7 / D7_7;
	L11_7 = G11_7 / D7_7;
	L12_7 = G12_7 / D7_7;

	// Step 10: Compute D8_8 and update eighth column
	D8_8 = hess_matrix[tid].Hess_mat(7, 7) - L8_1 * G8_1 - L8_2 * G8_2 - L8_3 * G8_3 - L8_4 * G8_4 - L8_5 * G8_5 - L8_6 * G8_6 - L8_7 * G8_7;
	G9_8 = hess_matrix[tid].Hess_mat(8, 7) - G9_1 * L8_1 - G9_2 * L8_2 - G9_3 * L8_3 - G9_4 * L8_4 - G9_5 * L8_5 - G9_6 * L8_6 - G9_7 * L8_7;
	G10_8 = hess_matrix[tid].Hess_mat(9, 7) - G10_1 * L8_1 - G10_2 * L8_2 - G10_3 * L8_3 - G10_4 * L8_4 - G10_5 * L8_5 - G10_6 * L8_6 - G10_7 * L8_7;
	G11_8 = hess_matrix[tid].Hess_mat(10, 7) - G11_1 * L8_1 - G11_2 * L8_2 - G11_3 * L8_3 - G11_4 * L8_4 - G11_5 * L8_5 - G11_6 * L8_6 - G11_7 * L8_7;
	G12_8 = hess_matrix[tid].Hess_mat(11, 7) - G12_1 * L8_1 - G12_2 * L8_2 - G12_3 * L8_3 - G12_4 * L8_4 - G12_5 * L8_5 - G12_6 * L8_6 - G12_7 * L8_7;

	L9_8 = G9_8 / D8_8;
	L10_8 = G10_8 / D8_8;
	L11_8 = G11_8 / D8_8;
	L12_8 = G12_8 / D8_8;

	// Step 11: Compute D9_9 and update ninth column
	D9_9 = hess_matrix[tid].Hess_mat(8, 8) - L9_1 * G9_1 - L9_2 * G9_2 - L9_3 * G9_3 - L9_4 * G9_4 - L9_5 * G9_5 - L9_6 * G9_6 - L9_7 * G9_7 - L9_8 * G9_8;
	G10_9 = hess_matrix[tid].Hess_mat(9, 8) - G10_1 * L9_1 - G10_2 * L9_2 - G10_3 * L9_3 - G10_4 * L9_4 - G10_5 * L9_5 - G10_6 * L9_6 - G10_7 * L9_7 - G10_8 * L9_8;
	G11_9 = hess_matrix[tid].Hess_mat(10, 8) - G11_1 * L9_1 - G11_2 * L9_2 - G11_3 * L9_3 - G11_4 * L9_4 - G11_5 * L9_5 - G11_6 * L9_6 - G11_7 * L9_7 - G11_8 * L9_8;
	G12_9 = hess_matrix[tid].Hess_mat(11, 8) - G12_1 * L9_1 - G12_2 * L9_2 - G12_3 * L9_3 - G12_4 * L9_4 - G12_5 * L9_5 - G12_6 * L9_6 - G12_7 * L9_7 - G12_8 * L9_8;

	L10_9 = G10_9 / D9_9;
	L11_9 = G11_9 / D9_9;
	L12_9 = G12_9 / D9_9;
	D10_10 = hess_matrix[tid].Hess_mat(9, 9)
		- L10_1 * G10_1 - L10_2 * G10_2 - L10_3 * G10_3 - L10_4 * G10_4
		- L10_5 * G10_5 - L10_6 * G10_6 - L10_7 * G10_7 - L10_8 * G10_8
		- L10_9 * G10_9;

	G11_10 = hess_matrix[tid].Hess_mat(10, 9)
		- G11_1 * L10_1 - G11_2 * L10_2 - G11_3 * L10_3 - G11_4 * L10_4
		- G11_5 * L10_5 - G11_6 * L10_6 - G11_7 * L10_7 - G11_8 * L10_8
		- G11_9 * L10_9;

	G12_10 = hess_matrix[tid].Hess_mat(11, 9)
		- G12_1 * L10_1 - G12_2 * L10_2 - G12_3 * L10_3 - G12_4 * L10_4
		- G12_5 * L10_5 - G12_6 * L10_6 - G12_7 * L10_7 - G12_8 * L10_8
		- G12_9 * L10_9;

	L11_10 = G11_10 / D10_10;
	L12_10 = G12_10 / D10_10;

	// Step 13: Compute D11_11 and update eleventh column
	D11_11 = hess_matrix[tid].Hess_mat(10, 10)
		- L11_1 * G11_1 - L11_2 * G11_2 - L11_3 * G11_3 - L11_4 * G11_4
		- L11_5 * G11_5 - L11_6 * G11_6 - L11_7 * G11_7 - L11_8 * G11_8
		- L11_9 * G11_9 - L11_10 * G11_10;

	G12_11 = hess_matrix[tid].Hess_mat(11, 10)
		- G12_1 * L11_1 - G12_2 * L11_2 - G12_3 * L11_3 - G12_4 * L11_4
		- G12_5 * L11_5 - G12_6 * L11_6 - G12_7 * L11_7 - G12_8 * L11_8
		- G12_9 * L11_9 - G12_10 * L11_10;

	L12_11 = G12_11 / D11_11;

	// Step 14: Compute D12_12 and update twelfth column
	D12_12 = hess_matrix[tid].Hess_mat(11, 11)
		- L12_1 * G12_1 - L12_2 * G12_2 - L12_3 * G12_3 - L12_4 * G12_4
		- L12_5 * G12_5 - L12_6 * G12_6 - L12_7 * G12_7 - L12_8 * G12_8
		- L12_9 * G12_9 - L12_10 * G12_10 - L12_11 * G12_11;

	float IL2_1, IL3_1, IL3_2, IL4_1, IL4_2, IL4_3, IL5_1, IL5_2, IL5_3, IL5_4;
	float IL6_1, IL6_2, IL6_3, IL6_4, IL6_5, IL7_1, IL7_2, IL7_3, IL7_4, IL7_5, IL7_6;
	float IL8_1, IL8_2, IL8_3, IL8_4, IL8_5, IL8_6, IL8_7;
	float IL9_1, IL9_2, IL9_3, IL9_4, IL9_5, IL9_6, IL9_7, IL9_8;
	float IL10_1, IL10_2, IL10_3, IL10_4, IL10_5, IL10_6, IL10_7, IL10_8, IL10_9;
	float IL11_1, IL11_2, IL11_3, IL11_4, IL11_5, IL11_6, IL11_7, IL11_8, IL11_9, IL11_10;
	float IL12_1, IL12_2, IL12_3, IL12_4, IL12_5, IL12_6, IL12_7, IL12_8, IL12_9, IL12_10, IL12_11;

	IL2_1 = -(L2_1);

	IL3_1 = -(L3_1 + L3_2 * IL2_1);
	IL3_2 = -(L3_2);

	IL4_1 = -(L4_1 + L4_2 * IL2_1 + L4_3 * IL3_1);
	IL4_2 = -(L4_2 + L4_3 * IL3_2);
	IL4_3 = -(L4_3);

	IL5_1 = -(L5_1 + L5_2 * IL2_1 + L5_3 * IL3_1 + L5_4 * IL4_1);
	IL5_2 = -(L5_2 + L5_3 * IL3_2 + L5_4 * IL4_2);
	IL5_3 = -(L5_3 + L5_4 * IL4_3);
	IL5_4 = -(L5_4);

	IL6_1 = -(L6_1 + L6_2 * IL2_1 + L6_3 * IL3_1 + L6_4 * IL4_1 + L6_5 * IL5_1);
	IL6_2 = -(L6_2 + L6_3 * IL3_2 + L6_4 * IL4_2 + L6_5 * IL5_2);
	IL6_3 = -(L6_3 + L6_4 * IL4_3 + L6_5 * IL5_3);
	IL6_4 = -(L6_4 + L6_5 * IL5_4);
	IL6_5 = -(L6_5);

	IL7_1 = -(L7_1 + L7_2 * IL2_1 + L7_3 * IL3_1 + L7_4 * IL4_1 + L7_5 * IL5_1 + L7_6 * IL6_1);
	IL7_2 = -(L7_2 + L7_3 * IL3_2 + L7_4 * IL4_2 + L7_5 * IL5_2 + L7_6 * IL6_2);
	IL7_3 = -(L7_3 + L7_4 * IL4_3 + L7_5 * IL5_3 + L7_6 * IL6_3);
	IL7_4 = -(L7_4 + L7_5 * IL5_4 + L7_6 * IL6_4);
	IL7_5 = -(L7_5 + L7_6 * IL6_5);
	IL7_6 = -(L7_6);

	IL8_1 = -(L8_1 + L8_2 * IL2_1 + L8_3 * IL3_1 + L8_4 * IL4_1 + L8_5 * IL5_1 + L8_6 * IL6_1 + L8_7 * IL7_1);
	IL8_2 = -(L8_2 + L8_3 * IL3_2 + L8_4 * IL4_2 + L8_5 * IL5_2 + L8_6 * IL6_2 + L8_7 * IL7_2);
	IL8_3 = -(L8_3 + L8_4 * IL4_3 + L8_5 * IL5_3 + L8_6 * IL6_3 + L8_7 * IL7_3);
	IL8_4 = -(L8_4 + L8_5 * IL5_4 + L8_6 * IL6_4 + L8_7 * IL7_4);
	IL8_5 = -(L8_5 + L8_6 * IL6_5 + L8_7 * IL7_5);
	IL8_6 = -(L8_6 + L8_7 * IL7_6);
	IL8_7 = -(L8_7);

	IL9_1 = -(L9_1 + L9_2 * IL2_1 + L9_3 * IL3_1 + L9_4 * IL4_1 + L9_5 * IL5_1 + L9_6 * IL6_1 + L9_7 * IL7_1 + L9_8 * IL8_1);
	IL9_2 = -(L9_2 + L9_3 * IL3_2 + L9_4 * IL4_2 + L9_5 * IL5_2 + L9_6 * IL6_2 + L9_7 * IL7_2 + L9_8 * IL8_2);
	IL9_3 = -(L9_3 + L9_4 * IL4_3 + L9_5 * IL5_3 + L9_6 * IL6_3 + L9_7 * IL7_3 + L9_8 * IL8_3);
	IL9_4 = -(L9_4 + L9_5 * IL5_4 + L9_6 * IL6_4 + L9_7 * IL7_4 + L9_8 * IL8_4);
	IL9_5 = -(L9_5 + L9_6 * IL6_5 + L9_7 * IL7_5 + L9_8 * IL8_5);
	IL9_6 = -(L9_6 + L9_7 * IL7_6 + L9_8 * IL8_6);
	IL9_7 = -(L9_7 + L9_8 * IL8_7);
	IL9_8 = -(L9_8);

	IL10_1 = -(L10_1 + L10_2 * IL2_1 + L10_3 * IL3_1 + L10_4 * IL4_1 + L10_5 * IL5_1 + L10_6 * IL6_1 + L10_7 * IL7_1 + L10_8 * IL8_1 + L10_9 * IL9_1);
	IL10_2 = -(L10_2 + L10_3 * IL3_2 + L10_4 * IL4_2 + L10_5 * IL5_2 + L10_6 * IL6_2 + L10_7 * IL7_2 + L10_8 * IL8_2 + L10_9 * IL9_2);
	IL10_3 = -(L10_3 + L10_4 * IL4_3 + L10_5 * IL5_3 + L10_6 * IL6_3 + L10_7 * IL7_3 + L10_8 * IL8_3 + L10_9 * IL9_3);
	IL10_4 = -(L10_4 + L10_5 * IL5_4 + L10_6 * IL6_4 + L10_7 * IL7_4 + L10_8 * IL8_4 + L10_9 * IL9_4);
	IL10_5 = -(L10_5 + L10_6 * IL6_5 + L10_7 * IL7_5 + L10_8 * IL8_5 + L10_9 * IL9_5);
	IL10_6 = -(L10_6 + L10_7 * IL7_6 + L10_8 * IL8_6 + L10_9 * IL9_6);
	IL10_7 = -(L10_7 + L10_8 * IL8_7 + L10_9 * IL9_7);
	IL10_8 = -(L10_8 + L10_9 * IL9_8);
	IL10_9 = -(L10_9);

	IL11_1 = -(L11_1 + L11_2 * IL2_1 + L11_3 * IL3_1 + L11_4 * IL4_1 + L11_5 * IL5_1 + L11_6 * IL6_1 + L11_7 * IL7_1 + L11_8 * IL8_1 + L11_9 * IL9_1 + L11_10 * IL10_1);
	IL11_2 = -(L11_2 + L11_3 * IL3_2 + L11_4 * IL4_2 + L11_5 * IL5_2 + L11_6 * IL6_2 + L11_7 * IL7_2 + L11_8 * IL8_2 + L11_9 * IL9_2 + L11_10 * IL10_2);
	IL11_3 = -(L11_3 + L11_4 * IL4_3 + L11_5 * IL5_3 + L11_6 * IL6_3 + L11_7 * IL7_3 + L11_8 * IL8_3 + L11_9 * IL9_3 + L11_10 * IL10_3);
	IL11_4 = -(L11_4 + L11_5 * IL5_4 + L11_6 * IL6_4 + L11_7 * IL7_4 + L11_8 * IL8_4 + L11_9 * IL9_4 + L11_10 * IL10_4);
	IL11_5 = -(L11_5 + L11_6 * IL6_5 + L11_7 * IL7_5 + L11_8 * IL8_5 + L11_9 * IL9_5 + L11_10 * IL10_5);
	IL11_6 = -(L11_6 + L11_7 * IL7_6 + L11_8 * IL8_6 + L11_9 * IL9_6 + L11_10 * IL10_6);
	IL11_7 = -(L11_7 + L11_8 * IL8_7 + L11_9 * IL9_7 + L11_10 * IL10_7);
	IL11_8 = -(L11_8 + L11_9 * IL9_8 + L11_10 * IL10_8);
	IL11_9 = -(L11_9 + L11_10 * IL10_9);
	IL11_10 = -(L11_10);

	IL12_1 = -(L12_1 + L12_2 * IL2_1 + L12_3 * IL3_1 + L12_4 * IL4_1 + L12_5 * IL5_1 + L12_6 * IL6_1 + L12_7 * IL7_1 + L12_8 * IL8_1 + L12_9 * IL9_1 + L12_10 * IL10_1 + L12_11 * IL11_1);
	IL12_2 = -(L12_2 + L12_3 * IL3_2 + L12_4 * IL4_2 + L12_5 * IL5_2 + L12_6 * IL6_2 + L12_7 * IL7_2 + L12_8 * IL8_2 + L12_9 * IL9_2 + L12_10 * IL10_2 + L12_11 * IL11_2);
	IL12_3 = -(L12_3 + L12_4 * IL4_3 + L12_5 * IL5_3 + L12_6 * IL6_3 + L12_7 * IL7_3 + L12_8 * IL8_3 + L12_9 * IL9_3 + L12_10 * IL10_3 + L12_11 * IL11_3);
	IL12_4 = -(L12_4 + L12_5 * IL5_4 + L12_6 * IL6_4 + L12_7 * IL7_4 + L12_8 * IL8_4 + L12_9 * IL9_4 + L12_10 * IL10_4 + L12_11 * IL11_4);
	IL12_5 = -(L12_5 + L12_6 * IL6_5 + L12_7 * IL7_5 + L12_8 * IL8_5 + L12_9 * IL9_5 + L12_10 * IL10_5 + L12_11 * IL11_5);
	IL12_6 = -(L12_6 + L12_7 * IL7_6 + L12_8 * IL8_6 + L12_9 * IL9_6 + L12_10 * IL10_6 + L12_11 * IL11_6);
	IL12_7 = -(L12_7 + L12_8 * IL8_7 + L12_9 * IL9_7 + L12_10 * IL10_7 + L12_11 * IL11_7);
	IL12_8 = -(L12_8 + L12_9 * IL9_8 + L12_10 * IL10_8 + L12_11 * IL11_8);
	IL12_9 = -(L12_9 + L12_10 * IL10_9 + L12_11 * IL11_9);
	IL12_10 = -(L12_10 + L12_11 * IL11_10);
	IL12_11 = -(L12_11);


	// 12x12 矩阵的逆矩阵计算
	float IG1_1, IG1_2, IG1_3, IG1_4, IG1_5, IG1_6, IG1_7, IG1_8, IG1_9, IG1_10, IG1_11, IG1_12;
	float IG2_2, IG2_3, IG2_4, IG2_5, IG2_6, IG2_7, IG2_8, IG2_9, IG2_10, IG2_11, IG2_12;
	float IG3_3, IG3_4, IG3_5, IG3_6, IG3_7, IG3_8, IG3_9, IG3_10, IG3_11, IG3_12;
	float IG4_4, IG4_5, IG4_6, IG4_7, IG4_8, IG4_9, IG4_10, IG4_11, IG4_12;
	float IG5_5, IG5_6, IG5_7, IG5_8, IG5_9, IG5_10, IG5_11, IG5_12;
	float IG6_6, IG6_7, IG6_8, IG6_9, IG6_10, IG6_11, IG6_12;
	float IG7_7, IG7_8, IG7_9, IG7_10, IG7_11, IG7_12;
	float IG8_8, IG8_9, IG8_10, IG8_11, IG8_12;
	float IG9_9, IG9_10, IG9_11, IG9_12;
	float IG10_10, IG10_11, IG10_12;
	float IG11_11, IG11_12;
	float IG12_12;

	// 按照递推规则计算逆矩阵项
	IG1_1 = 1 / D1_1;
	IG1_2 = IL2_1 / D2_2;
	IG1_3 = IL3_1 / D3_3;
	IG1_4 = IL4_1 / D4_4;
	IG1_5 = IL5_1 / D5_5;
	IG1_6 = IL6_1 / D6_6;
	IG1_7 = IL7_1 / D7_7;
	IG1_8 = IL8_1 / D8_8;
	IG1_9 = IL9_1 / D9_9;
	IG1_10 = IL10_1 / D10_10;
	IG1_11 = IL11_1 / D11_11;
	IG1_12 = IL12_1 / D12_12;

	IG2_2 = 1 / D2_2;
	IG2_3 = IL3_2 / D3_3;
	IG2_4 = IL4_2 / D4_4;
	IG2_5 = IL5_2 / D5_5;
	IG2_6 = IL6_2 / D6_6;
	IG2_7 = IL7_2 / D7_7;
	IG2_8 = IL8_2 / D8_8;
	IG2_9 = IL9_2 / D9_9;
	IG2_10 = IL10_2 / D10_10;
	IG2_11 = IL11_2 / D11_11;
	IG2_12 = IL12_2 / D12_12;

	IG3_3 = 1 / D3_3;
	IG3_4 = IL4_3 / D4_4;
	IG3_5 = IL5_3 / D5_5;
	IG3_6 = IL6_3 / D6_6;
	IG3_7 = IL7_3 / D7_7;
	IG3_8 = IL8_3 / D8_8;
	IG3_9 = IL9_3 / D9_9;
	IG3_10 = IL10_3 / D10_10;
	IG3_11 = IL11_3 / D11_11;
	IG3_12 = IL12_3 / D12_12;

	IG4_4 = 1 / D4_4;
	IG4_5 = IL5_4 / D5_5;
	IG4_6 = IL6_4 / D6_6;
	IG4_7 = IL7_4 / D7_7;
	IG4_8 = IL8_4 / D8_8;
	IG4_9 = IL9_4 / D9_9;
	IG4_10 = IL10_4 / D10_10;
	IG4_11 = IL11_4 / D11_11;
	IG4_12 = IL12_4 / D12_12;

	IG5_5 = 1 / D5_5;
	IG5_6 = IL6_5 / D6_6;
	IG5_7 = IL7_5 / D7_7;
	IG5_8 = IL8_5 / D8_8;
	IG5_9 = IL9_5 / D9_9;
	IG5_10 = IL10_5 / D10_10;
	IG5_11 = IL11_5 / D11_11;
	IG5_12 = IL12_5 / D12_12;

	IG6_6 = 1 / D6_6;
	IG6_7 = IL7_6 / D7_7;
	IG6_8 = IL8_6 / D8_8;
	IG6_9 = IL9_6 / D9_9;
	IG6_10 = IL10_6 / D10_10;
	IG6_11 = IL11_6 / D11_11;
	IG6_12 = IL12_6 / D12_12;

	IG7_7 = 1 / D7_7;
	IG7_8 = IL8_7 / D8_8;
	IG7_9 = IL9_7 / D9_9;
	IG7_10 = IL10_7 / D10_10;
	IG7_11 = IL11_7 / D11_11;
	IG7_12 = IL12_7 / D12_12;

	IG8_8 = 1 / D8_8;
	IG8_9 = IL9_8 / D9_9;
	IG8_10 = IL10_8 / D10_10;
	IG8_11 = IL11_8 / D11_11;
	IG8_12 = IL12_8 / D12_12;

	IG9_9 = 1 / D9_9;
	IG9_10 = IL10_9 / D10_10;
	IG9_11 = IL11_9 / D11_11;
	IG9_12 = IL12_9 / D12_12;

	IG10_10 = 1 / D10_10;
	IG10_11 = IL11_10 / D11_11;
	IG10_12 = IL12_10 / D12_12;

	IG11_11 = 1 / D11_11;
	IG11_12 = IL12_11 / D12_12;

	IG12_12 = 1 / D12_12;
	hess_matrix[tid].Hess_mat_inv(0, 0) = IG1_1 + IG1_2 * IL2_1 + IG1_3 * IL3_1 + IG1_4 * IL4_1 + IG1_5 * IL5_1 + IG1_6 * IL6_1 + IG1_7 * IL7_1 + IG1_8 * IL8_1 + IG1_9 * IL9_1 + IG1_10 * IL10_1 + IG1_11 * IL11_1 + IG1_12 * IL12_1;

	hess_matrix[tid].Hess_mat_inv(1, 0) = IG2_2 * IL2_1 + IG2_3 * IL3_1 + IG2_4 * IL4_1 + IG2_5 * IL5_1 + IG2_6 * IL6_1 + IG2_7 * IL7_1 + IG2_8 * IL8_1 + IG2_9 * IL9_1 + IG2_10 * IL10_1 + IG2_11 * IL11_1 + IG2_12 * IL12_1;
	hess_matrix[tid].Hess_mat_inv(1, 1) = IG2_2 + IG2_3 * IL3_2 + IG2_4 * IL4_2 + IG2_5 * IL5_2 + IG2_6 * IL6_2 + IG2_7 * IL7_2 + IG2_8 * IL8_2 + IG2_9 * IL9_2 + IG2_10 * IL10_2 + IG2_11 * IL11_2 + IG2_12 * IL12_2;

	hess_matrix[tid].Hess_mat_inv(2, 0) = IG3_3 * IL3_1 + IG3_4 * IL4_1 + IG3_5 * IL5_1 + IG3_6 * IL6_1 + IG3_7 * IL7_1 + IG3_8 * IL8_1 + IG3_9 * IL9_1 + IG3_10 * IL10_1 + IG3_11 * IL11_1 + IG3_12 * IL12_1;
	hess_matrix[tid].Hess_mat_inv(2, 1) = IG3_3 * IL3_2 + IG3_4 * IL4_2 + IG3_5 * IL5_2 + IG3_6 * IL6_2 + IG3_7 * IL7_2 + IG3_8 * IL8_2 + IG3_9 * IL9_2 + IG3_10 * IL10_2 + IG3_11 * IL11_2 + IG3_12 * IL12_2;
	hess_matrix[tid].Hess_mat_inv(2, 2) = IG3_3 + IG3_4 * IL4_3 + IG3_5 * IL5_3 + IG3_6 * IL6_3 + IG3_7 * IL7_3 + IG3_8 * IL8_3 + IG3_9 * IL9_3 + IG3_10 * IL10_3 + IG3_11 * IL11_3 + IG3_12 * IL12_3;

	hess_matrix[tid].Hess_mat_inv(3, 0) = IG4_4 * IL4_1 + IG4_5 * IL5_1 + IG4_6 * IL6_1 + IG4_7 * IL7_1 + IG4_8 * IL8_1 + IG4_9 * IL9_1 + IG4_10 * IL10_1 + IG4_11 * IL11_1 + IG4_12 * IL12_1;
	hess_matrix[tid].Hess_mat_inv(3, 1) = IG4_4 * IL4_2 + IG4_5 * IL5_2 + IG4_6 * IL6_2 + IG4_7 * IL7_2 + IG4_8 * IL8_2 + IG4_9 * IL9_2 + IG4_10 * IL10_2 + IG4_11 * IL11_2 + IG4_12 * IL12_2;
	hess_matrix[tid].Hess_mat_inv(3, 2) = IG4_4 * IL4_3 + IG4_5 * IL5_3 + IG4_6 * IL6_3 + IG4_7 * IL7_3 + IG4_8 * IL8_3 + IG4_9 * IL9_3 + IG4_10 * IL10_3 + IG4_11 * IL11_3 + IG4_12 * IL12_3;
	hess_matrix[tid].Hess_mat_inv(3, 3) = IG4_4 + IG4_5 * IL5_4 + IG4_6 * IL6_4 + IG4_7 * IL7_4 + IG4_8 * IL8_4 + IG4_9 * IL9_4 + IG4_10 * IL10_4 + IG4_11 * IL11_4 + IG4_12 * IL12_4;

	hess_matrix[tid].Hess_mat_inv(4, 0) = IG5_5 * IL5_1 + IG5_6 * IL6_1 + IG5_7 * IL7_1 + IG5_8 * IL8_1 + IG5_9 * IL9_1 + IG5_10 * IL10_1 + IG5_11 * IL11_1 + IG5_12 * IL12_1;
	hess_matrix[tid].Hess_mat_inv(4, 1) = IG5_5 * IL5_2 + IG5_6 * IL6_2 + IG5_7 * IL7_2 + IG5_8 * IL8_2 + IG5_9 * IL9_2 + IG5_10 * IL10_2 + IG5_11 * IL11_2 + IG5_12 * IL12_2;
	hess_matrix[tid].Hess_mat_inv(4, 2) = IG5_5 * IL5_3 + IG5_6 * IL6_3 + IG5_7 * IL7_3 + IG5_8 * IL8_3 + IG5_9 * IL9_3 + IG5_10 * IL10_3 + IG5_11 * IL11_3 + IG5_12 * IL12_3;
	hess_matrix[tid].Hess_mat_inv(4, 3) = IG5_5 * IL5_4 + IG5_6 * IL6_4 + IG5_7 * IL7_4 + IG5_8 * IL8_4 + IG5_9 * IL9_4 + IG5_10 * IL10_4 + IG5_11 * IL11_4 + IG5_12 * IL12_4;
	hess_matrix[tid].Hess_mat_inv(4, 4) = IG5_5 + IG5_6 * IL6_5 + IG5_7 * IL7_5 + IG5_8 * IL8_5 + IG5_9 * IL9_5 + IG5_10 * IL10_5 + IG5_11 * IL11_5 + IG5_12 * IL12_5;

	hess_matrix[tid].Hess_mat_inv(5, 0) = IG6_6 * IL6_1 + IG6_7 * IL7_1 + IG6_8 * IL8_1 + IG6_9 * IL9_1 + IG6_10 * IL10_1 + IG6_11 * IL11_1 + IG6_12 * IL12_1;
	hess_matrix[tid].Hess_mat_inv(5, 1) = IG6_6 * IL6_2 + IG6_7 * IL7_2 + IG6_8 * IL8_2 + IG6_9 * IL9_2 + IG6_10 * IL10_2 + IG6_11 * IL11_2 + IG6_12 * IL12_2;
	hess_matrix[tid].Hess_mat_inv(5, 2) = IG6_6 * IL6_3 + IG6_7 * IL7_3 + IG6_8 * IL8_3 + IG6_9 * IL9_3 + IG6_10 * IL10_3 + IG6_11 * IL11_3 + IG6_12 * IL12_3;
	hess_matrix[tid].Hess_mat_inv(5, 3) = IG6_6 * IL6_4 + IG6_7 * IL7_4 + IG6_8 * IL8_4 + IG6_9 * IL9_4 + IG6_10 * IL10_4 + IG6_11 * IL11_4 + IG6_12 * IL12_4;
	hess_matrix[tid].Hess_mat_inv(5, 4) = IG6_6 * IL6_5 + IG6_7 * IL7_5 + IG6_8 * IL8_5 + IG6_9 * IL9_5 + IG6_10 * IL10_5 + IG6_11 * IL11_5 + IG6_12 * IL12_5;
	hess_matrix[tid].Hess_mat_inv(5, 5) = IG6_6 + IG6_7 * IL7_6 + IG6_8 * IL8_6 + IG6_9 * IL9_6 + IG6_10 * IL10_6 + IG6_11 * IL11_6 + IG6_12 * IL12_6;

	hess_matrix[tid].Hess_mat_inv(6, 0) = IG7_7 * IL7_1 + IG7_8 * IL8_1 + IG7_9 * IL9_1 + IG7_10 * IL10_1 + IG7_11 * IL11_1 + IG7_12 * IL12_1;
	hess_matrix[tid].Hess_mat_inv(6, 1) = IG7_7 * IL7_2 + IG7_8 * IL8_2 + IG7_9 * IL9_2 + IG7_10 * IL10_2 + IG7_11 * IL11_2 + IG7_12 * IL12_2;
	hess_matrix[tid].Hess_mat_inv(6, 2) = IG7_7 * IL7_3 + IG7_8 * IL8_3 + IG7_9 * IL9_3 + IG7_10 * IL10_3 + IG7_11 * IL11_3 + IG7_12 * IL12_3;
	hess_matrix[tid].Hess_mat_inv(6, 3) = IG7_7 * IL7_4 + IG7_8 * IL8_4 + IG7_9 * IL9_4 + IG7_10 * IL10_4 + IG7_11 * IL11_4 + IG7_12 * IL12_4;
	hess_matrix[tid].Hess_mat_inv(6, 4) = IG7_7 * IL7_5 + IG7_8 * IL8_5 + IG7_9 * IL9_5 + IG7_10 * IL10_5 + IG7_11 * IL11_5 + IG7_12 * IL12_5;
	hess_matrix[tid].Hess_mat_inv(6, 5) = IG7_7 * IL7_6 + IG7_8 * IL8_6 + IG7_9 * IL9_6 + IG7_10 * IL10_6 + IG7_11 * IL11_6 + IG7_12 * IL12_6;
	hess_matrix[tid].Hess_mat_inv(6, 6) = IG7_7 + IG7_8 * IL8_7 + IG7_9 * IL9_7 + IG7_10 * IL10_7 + IG7_11 * IL11_7 + IG7_12 * IL12_7;

	hess_matrix[tid].Hess_mat_inv(7, 0) = IG8_8 * IL8_1 + IG8_9 * IL9_1 + IG8_10 * IL10_1 + IG8_11 * IL11_1 + IG8_12 * IL12_1;
	hess_matrix[tid].Hess_mat_inv(7, 1) = IG8_8 * IL8_2 + IG8_9 * IL9_2 + IG8_10 * IL10_2 + IG8_11 * IL11_2 + IG8_12 * IL12_2;
	hess_matrix[tid].Hess_mat_inv(7, 2) = IG8_8 * IL8_3 + IG8_9 * IL9_3 + IG8_10 * IL10_3 + IG8_11 * IL11_3 + IG8_12 * IL12_3;
	hess_matrix[tid].Hess_mat_inv(7, 3) = IG8_8 * IL8_4 + IG8_9 * IL9_4 + IG8_10 * IL10_4 + IG8_11 * IL11_4 + IG8_12 * IL12_4;
	hess_matrix[tid].Hess_mat_inv(7, 4) = IG8_8 * IL8_5 + IG8_9 * IL9_5 + IG8_10 * IL10_5 + IG8_11 * IL11_5 + IG8_12 * IL12_5;
	hess_matrix[tid].Hess_mat_inv(7, 5) = IG8_8 * IL8_6 + IG8_9 * IL9_6 + IG8_10 * IL10_6 + IG8_11 * IL11_6 + IG8_12 * IL12_6;
	hess_matrix[tid].Hess_mat_inv(7, 6) = IG8_8 * IL8_7 + IG8_9 * IL9_7 + IG8_10 * IL10_7 + IG8_11 * IL11_7 + IG8_12 * IL12_7;
	hess_matrix[tid].Hess_mat_inv(7, 7) = IG8_8 + IG8_9 * IL9_8 + IG8_10 * IL10_8 + IG8_11 * IL11_8 + IG8_12 * IL12_8;

	hess_matrix[tid].Hess_mat_inv(8, 0) = IG9_9 * IL9_1 + IG9_10 * IL10_1 + IG9_11 * IL11_1 + IG9_12 * IL12_1;
	hess_matrix[tid].Hess_mat_inv(8, 1) = IG9_9 * IL9_2 + IG9_10 * IL10_2 + IG9_11 * IL11_2 + IG9_12 * IL12_2;
	hess_matrix[tid].Hess_mat_inv(8, 2) = IG9_9 * IL9_3 + IG9_10 * IL10_3 + IG9_11 * IL11_3 + IG9_12 * IL12_3;
	hess_matrix[tid].Hess_mat_inv(8, 3) = IG9_9 * IL9_4 + IG9_10 * IL10_4 + IG9_11 * IL11_4 + IG9_12 * IL12_4;
	hess_matrix[tid].Hess_mat_inv(8, 4) = IG9_9 * IL9_5 + IG9_10 * IL10_5 + IG9_11 * IL11_5 + IG9_12 * IL12_5;
	hess_matrix[tid].Hess_mat_inv(8, 5) = IG9_9 * IL9_6 + IG9_10 * IL10_6 + IG9_11 * IL11_6 + IG9_12 * IL12_6;
	hess_matrix[tid].Hess_mat_inv(8, 6) = IG9_9 * IL9_7 + IG9_10 * IL10_7 + IG9_11 * IL11_7 + IG9_12 * IL12_7;
	hess_matrix[tid].Hess_mat_inv(8, 7) = IG9_9 * IL9_8 + IG9_10 * IL10_8 + IG9_11 * IL11_8 + IG9_12 * IL12_8;
	hess_matrix[tid].Hess_mat_inv(8, 8) = IG9_9 + IG9_10 * IL10_9 + IG9_11 * IL11_9 + IG9_12 * IL12_9;

	hess_matrix[tid].Hess_mat_inv(9, 0) = IG10_10 * IL10_1 + IG10_11 * IL11_1 + IG10_12 * IL12_1;
	hess_matrix[tid].Hess_mat_inv(9, 1) = IG10_10 * IL10_2 + IG10_11 * IL11_2 + IG10_12 * IL12_2;
	hess_matrix[tid].Hess_mat_inv(9, 2) = IG10_10 * IL10_3 + IG10_11 * IL11_3 + IG10_12 * IL12_3;
	hess_matrix[tid].Hess_mat_inv(9, 3) = IG10_10 * IL10_4 + IG10_11 * IL11_4 + IG10_12 * IL12_4;
	hess_matrix[tid].Hess_mat_inv(9, 4) = IG10_10 * IL10_5 + IG10_11 * IL11_5 + IG10_12 * IL12_5;
	hess_matrix[tid].Hess_mat_inv(9, 5) = IG10_10 * IL10_6 + IG10_11 * IL11_6 + IG10_12 * IL12_6;
	hess_matrix[tid].Hess_mat_inv(9, 6) = IG10_10 * IL10_7 + IG10_11 * IL11_7 + IG10_12 * IL12_7;
	hess_matrix[tid].Hess_mat_inv(9, 7) = IG10_10 * IL10_8 + IG10_11 * IL11_8 + IG10_12 * IL12_8;
	hess_matrix[tid].Hess_mat_inv(9, 8) = IG10_10 * IL10_9 + IG10_11 * IL11_9 + IG10_12 * IL12_9;
	hess_matrix[tid].Hess_mat_inv(9, 9) = IG10_10 + IG10_11 * IL11_10 + IG10_12 * IL12_10;

	hess_matrix[tid].Hess_mat_inv(10, 0) = IG11_11 * IL11_1 + IG11_12 * IL12_1;
	hess_matrix[tid].Hess_mat_inv(10, 1) = IG11_11 * IL11_2 + IG11_12 * IL12_2;
	hess_matrix[tid].Hess_mat_inv(10, 2) = IG11_11 * IL11_3 + IG11_12 * IL12_3;
	hess_matrix[tid].Hess_mat_inv(10, 3) = IG11_11 * IL11_4 + IG11_12 * IL12_4;
	hess_matrix[tid].Hess_mat_inv(10, 4) = IG11_11 * IL11_5 + IG11_12 * IL12_5;
	hess_matrix[tid].Hess_mat_inv(10, 5) = IG11_11 * IL11_6 + IG11_12 * IL12_6;
	hess_matrix[tid].Hess_mat_inv(10, 6) = IG11_11 * IL11_7 + IG11_12 * IL12_7;
	hess_matrix[tid].Hess_mat_inv(10, 7) = IG11_11 * IL11_8 + IG11_12 * IL12_8;
	hess_matrix[tid].Hess_mat_inv(10, 8) = IG11_11 * IL11_9 + IG11_12 * IL12_9;
	hess_matrix[tid].Hess_mat_inv(10, 9) = IG11_11 * IL11_10 + IG11_12 * IL12_10;
	hess_matrix[tid].Hess_mat_inv(10, 10) = IG11_11 + IG11_12 * IL12_11;

	hess_matrix[tid].Hess_mat_inv(11, 0) = IG12_12 * IL12_1;
	hess_matrix[tid].Hess_mat_inv(11, 1) = IG12_12 * IL12_2;
	hess_matrix[tid].Hess_mat_inv(11, 2) = IG12_12 * IL12_3;
	hess_matrix[tid].Hess_mat_inv(11, 3) = IG12_12 * IL12_4;
	hess_matrix[tid].Hess_mat_inv(11, 4) = IG12_12 * IL12_5;
	hess_matrix[tid].Hess_mat_inv(11, 5) = IG12_12 * IL12_6;
	hess_matrix[tid].Hess_mat_inv(11, 6) = IG12_12 * IL12_7;
	hess_matrix[tid].Hess_mat_inv(11, 7) = IG12_12 * IL12_8;
	hess_matrix[tid].Hess_mat_inv(11, 8) = IG12_12 * IL12_9;
	hess_matrix[tid].Hess_mat_inv(11, 9) = IG12_12 * IL12_10;
	hess_matrix[tid].Hess_mat_inv(11, 10) = IG12_12 * IL12_11;
	hess_matrix[tid].Hess_mat_inv(11, 11) = IG12_12;

	for (int ii = 0; ii < 12; ii++)
	{
		for (int jj = ii + 1; jj < 12; jj++)
		{
			hess_matrix[tid].Hess_mat_inv(ii, jj) = hess_matrix[tid].Hess_mat_inv(jj, ii);
		}
	}
	hess_matrix[tid].valid = true;
}

extern "C" bool Get_Hess_gpu_float(float* Img, InterpCoef_struct* bic_matrix, std::vector<Hess_struct*> hess_matrix,
	std::vector<Pixel_2D_struct_forHess*> pool_index, Window_Cross_type cross
	, int imgW, int imgH, int window_R)
{
	dim3 blockSize(128);
	dim3 gridSize((imgH * imgW + blockSize.x - 1) / blockSize.x);

	float* Image_data;
	HANDLE_ERROR(cudaMalloc((void**)&Image_data, sizeof(float) * imgH * imgW));
	HANDLE_ERROR(cudaMemcpy(Image_data, Img, sizeof(float) * imgH * imgW, cudaMemcpyHostToDevice));
	InterpCoef_struct* Bic_data;
	HANDLE_ERROR(cudaMalloc((void**)&Bic_data, sizeof(InterpCoef_struct) * imgH * imgW));
	HANDLE_ERROR(cudaMemcpy(Bic_data, bic_matrix, sizeof(InterpCoef_struct) * imgH * imgW, cudaMemcpyHostToDevice));

	for (int ii = 0; ii < hess_matrix.size(); ii++)
	{
		Hess_struct* pool_cur_dev;
		HANDLE_ERROR(cudaMalloc((void**)&pool_cur_dev, sizeof(Hess_struct) * Mem_Pool_Size));
		Pixel_2D_struct_forHess* index_dev;
		HANDLE_ERROR(cudaMalloc((void**)&index_dev, sizeof(Pixel_2D_struct_forHess) * Mem_Pool_Size));
		HANDLE_ERROR(cudaMemcpy(index_dev, pool_index[ii], sizeof(Pixel_2D_struct_forHess) * Mem_Pool_Size, cudaMemcpyHostToDevice));
		Get_hess_float << <gridSize, blockSize >> > (Image_data, Bic_data, pool_cur_dev, index_dev, imgW, imgH, window_R, cross);
		HANDLE_ERROR(cudaMemcpy(hess_matrix[ii], pool_cur_dev, sizeof(Hess_struct) * Mem_Pool_Size, cudaMemcpyDeviceToHost));

		cudaFree(pool_cur_dev);
		cudaFree(index_dev);
	}
	cudaFree(Image_data);
	cudaFree(Bic_data);
	return true;
}
extern "C" bool Get_Hess2_gpu_float(float* Img, InterpCoef_struct* bic_matrix, std::vector<Hess_struct2*> hess_matrix,
	std::vector<Pixel_2D_struct_forHess*> pool_index, Window_Cross_type cross
	, int imgW, int imgH, int window_R)
{
	dim3 blockSize(128);
	dim3 gridSize((imgH * imgW + blockSize.x - 1) / blockSize.x);

	float* Image_data;
	HANDLE_ERROR(cudaMalloc((void**)&Image_data, sizeof(float) * imgH * imgW));
	HANDLE_ERROR(cudaMemcpy(Image_data, Img, sizeof(float) * imgH * imgW, cudaMemcpyHostToDevice));
	InterpCoef_struct* Bic_data;
	HANDLE_ERROR(cudaMalloc((void**)&Bic_data, sizeof(InterpCoef_struct) * imgH * imgW));
	HANDLE_ERROR(cudaMemcpy(Bic_data, bic_matrix, sizeof(InterpCoef_struct) * imgH * imgW, cudaMemcpyHostToDevice));

	for (int ii = 0; ii < hess_matrix.size(); ii++)
	{
		Hess_struct2* pool_cur_dev;
		HANDLE_ERROR(cudaMalloc((void**)&pool_cur_dev, sizeof(Hess_struct2) * Mem_Pool_Size));
		Pixel_2D_struct_forHess* index_dev;
		HANDLE_ERROR(cudaMalloc((void**)&index_dev, sizeof(Pixel_2D_struct_forHess) * Mem_Pool_Size));
		HANDLE_ERROR(cudaMemcpy(index_dev, pool_index[ii], sizeof(Pixel_2D_struct_forHess) * Mem_Pool_Size, cudaMemcpyHostToDevice));
		Get_hess2_float << <gridSize, blockSize >> > (Image_data, Bic_data, pool_cur_dev, index_dev, imgW, imgH, window_R, cross);
		HANDLE_ERROR(cudaMemcpy(hess_matrix[ii], pool_cur_dev, sizeof(Hess_struct2) * Mem_Pool_Size, cudaMemcpyDeviceToHost));

		cudaFree(pool_cur_dev);
		cudaFree(index_dev);
	}
	cudaFree(Image_data);
	cudaFree(Bic_data);
	return true;
}
//extern "C" bool Get_Hess_and_Bicvar_gpu_double(double* Img, double* mask_matrix, Hess_struct_double * hess_matrix, InterpCoef_struct_double * bic_matrix
//	, int imgW, int imgH, int window_R, int Step_Length, Window_Cross_type cross, Interpolation_method interp)
//{
//	return true;
//}

extern "C" bool Get_Bicvar_gpu_float(float* Img, InterpCoef_struct * bic_matrix, int imgW, int imgH, Interpolation_method interp)
{
	switch (interp)
	{
	case Neareast_Interpolation:
	{
		dim3 blockSize(256);
		dim3 gridSize((imgH * imgW + blockSize.x - 1) / blockSize.x);

		float* Image_data;
		HANDLE_ERROR(cudaMalloc((void**)&Image_data, sizeof(float) * imgH * imgW));
		HANDLE_ERROR(cudaMemcpy(Image_data, Img, sizeof(float) * imgH * imgW, cudaMemcpyHostToDevice));

		InterpCoef_struct* dev_bic;
		HANDLE_ERROR(cudaMalloc((void**)&dev_bic, sizeof(InterpCoef_struct) * imgW * imgH));


		// 调用核函数
		Get_bicvar_float_Near << <gridSize, blockSize >> > (Image_data, dev_bic, imgW, imgH);

		HANDLE_ERROR(cudaMemcpy(bic_matrix, dev_bic, sizeof(InterpCoef_struct) * imgH * imgW, cudaMemcpyDeviceToHost));

		cudaFree(Image_data);
		cudaFree(dev_bic);
		break;
	}
	case Liner_Interpolation:
	{
		dim3 blockSize(256);
		dim3 gridSize((imgH * imgW + blockSize.x - 1) / blockSize.x);

		float* Image_data;
		HANDLE_ERROR(cudaMalloc((void**)&Image_data, sizeof(float) * imgH * imgW));
		HANDLE_ERROR(cudaMemcpy(Image_data, Img, sizeof(float) * imgH * imgW, cudaMemcpyHostToDevice));

		InterpCoef_struct* dev_bic;
		HANDLE_ERROR(cudaMalloc((void**)&dev_bic, sizeof(InterpCoef_struct) * imgW * imgH));


		// 调用核函数
		Get_bicvar_float_Linear << <gridSize, blockSize >> > (Image_data, dev_bic, imgW, imgH);

		HANDLE_ERROR(cudaMemcpy(bic_matrix, dev_bic, sizeof(InterpCoef_struct) * imgH * imgW, cudaMemcpyDeviceToHost));

		cudaFree(Image_data);
		cudaFree(dev_bic);
		break;
	}
	case Cubic_Interpolation:
	{
		dim3 blockSize(256);
		dim3 gridSize((imgH * imgW + blockSize.x - 1) / blockSize.x);

		float* Image_data;
		HANDLE_ERROR(cudaMalloc((void**)&Image_data, sizeof(float) * imgH * imgW));
		HANDLE_ERROR(cudaMemcpy(Image_data, Img, sizeof(float) * imgH * imgW, cudaMemcpyHostToDevice));

		InterpCoef_struct* dev_bic;
		HANDLE_ERROR(cudaMalloc((void**)&dev_bic, sizeof(InterpCoef_struct) * imgW * imgH));


		// 调用核函数
		Get_bicvar_float_Cubic << <gridSize, blockSize >> > (Image_data, dev_bic, imgW, imgH);

		HANDLE_ERROR(cudaMemcpy(bic_matrix, dev_bic, sizeof(InterpCoef_struct) * imgH * imgW, cudaMemcpyDeviceToHost));

		cudaFree(Image_data);
		cudaFree(dev_bic);
		break;
	}
	case Quintic_Interpolation:
	default:
	{
		dim3 blockSize(256);
		dim3 gridSizew(((imgW / 2 + 1) * imgH + blockSize.x - 1) / blockSize.x);
		dim3 gridSizeh((imgW * (imgH / 2 + 1) + blockSize.x - 1) / blockSize.x);
		dim3 gridSize((imgH * imgW + blockSize.x - 1) / blockSize.x);

		int wid2 = imgW / 2 + 1;
		int hei2 = imgH / 2 + 1;

		cufftReal* BV = (cufftReal*)malloc(imgW * 1 * sizeof(cufftReal));
		for (int ii = 0; ii < imgW; ii++)
		{
			BV[ii] = 0;
		}
		BV[0] = 11.0 / 20.0;
		BV[1] = 13.0 / 60.0;
		BV[2] = 1.0 / 120.0;
		BV[imgW - 2] = 1.0 / 120.0;
		BV[imgW - 1] = 13.0 / 60.0;
		cufftReal* BVd;
		cudaMalloc((void**)&BVd, imgW * 1 * sizeof(cufftReal));
		cudaMemcpy(BVd, BV, imgW * 1 * sizeof(cufftReal), cudaMemcpyHostToDevice);
		cufftComplex* BV_sd;
		cudaMalloc((void**)&BV_sd, sizeof(cufftComplex) * (imgW / 2 + 1) * 1);

		cufftReal* BH = (cufftReal*)malloc(1 * imgH * sizeof(cufftReal));
		for (int ii = 0; ii < imgH; ii++)
		{
			BH[ii] = 0;
		}
		BH[0] = 11.0 / 20.0;
		BH[1] = 13.0 / 60.0;
		BH[2] = 1.0 / 120.0;
		BH[imgH - 2] = 1.0 / 120.0;
		BH[imgH - 1] = 13.0 / 60.0;
		cufftReal* BHd;
		cudaMalloc((void**)&BHd, imgH * 1 * sizeof(cufftReal));
		cudaMemcpy(BHd, BH, 1 * imgH * sizeof(cufftReal), cudaMemcpyHostToDevice);
		cufftComplex* BH_sd;
		cudaMalloc((void**)&BH_sd, sizeof(cufftComplex) * (imgH / 2 + 1) * 1);

		cufftHandle plan_BV, plan_BH;
		cufftPlan1d(&plan_BV, imgW, CUFFT_R2C, 1);
		cufftPlan1d(&plan_BH, imgH, CUFFT_R2C, 1);
		cufftExecR2C(plan_BV, BVd, BV_sd);
		cufftExecR2C(plan_BH, BHd, BH_sd);
		cudaFree(BVd);
		cudaFree(BHd);

		cufftReal* Image_data;
		HANDLE_ERROR(cudaMalloc((void**)&Image_data, sizeof(cufftReal) * imgH * imgW));
		HANDLE_ERROR(cudaMemcpy(Image_data, Img, sizeof(cufftReal) * imgH * imgW, cudaMemcpyHostToDevice));

		cufftComplex* fft_sd;
		cudaMalloc((void**)&fft_sd, (imgW / 2 + 1) * imgH * sizeof(cufftComplex));



		cufftHandle plan_V, plan_H;
		cufftHandle plan_iV, plan_iH;
		int n_V[1];
		n_V[0] = imgW;
		int n_H[1];
		n_H[0] = imgH;
		int inembed[2];
		int onembed[2];
		inembed[0] = imgW * imgH;  onembed[0] = imgW * imgH;
		inembed[1] = 1; onembed[0] = 1;
		cufftPlanMany(&plan_V, 1, n_V, inembed, imgH, 1, onembed, imgH, 1, CUFFT_R2C, imgH);
		cufftPlanMany(&plan_H, 1, n_H, inembed, 1, imgH, onembed, 1, imgH / 2 + 1, CUFFT_R2C, imgW);
		cufftPlanMany(&plan_iV, 1, n_V, inembed, imgH, 1, onembed, imgH, 1, CUFFT_C2R, imgH);
		cufftPlanMany(&plan_iH, 1, n_H, inembed, 1, imgH / 2 + 1, onembed, 1, imgH, CUFFT_C2R, imgW);

		cufftExecR2C(plan_V, Image_data, fft_sd);

		fft_Div_V_float << <gridSizew, blockSize >> > (fft_sd, BV_sd, imgW, wid2, imgH);
		cudaFree(BV_sd);

		cufftExecC2R(plan_iV, fft_sd, Image_data);

		cudaFree(fft_sd);
		cudaMalloc((void**)&fft_sd, (imgH / 2 + 1) * imgW * sizeof(cufftComplex));
		cufftExecR2C(plan_H, Image_data, fft_sd);

		fft_Div_H_float << <gridSizeh, blockSize >> > (fft_sd, BH_sd, imgW, imgH, hei2);
		cudaFree(BH_sd);

		cufftExecC2R(plan_iH, fft_sd, Image_data);
		cudaFree(fft_sd);

		InterpCoef_struct* dev_bic;
		HANDLE_ERROR(cudaMalloc((void**)&dev_bic, sizeof(InterpCoef_struct) * imgW * imgH));

		// 调用核函数
		Get_bicvar_float_Quintic << <gridSize, blockSize >> > (Image_data, dev_bic, imgW, imgH);


		HANDLE_ERROR(cudaMemcpy(bic_matrix, dev_bic, sizeof(InterpCoef_struct) * imgH * imgW, cudaMemcpyDeviceToHost));

		cudaFree(Image_data);
		cudaFree(dev_bic);

		cufftDestroy(plan_V);
		cufftDestroy(plan_H);
		cufftDestroy(plan_iV);
		cufftDestroy(plan_iH);
		cufftDestroy(plan_BV);
		cufftDestroy(plan_BH);
		free(BH);
		free(BV);
	}
		break;
	}

	return true;
}

//extern "C" bool Get_Bicvar_gpu_double(double* Img, InterpCoef_struct_double * bic_matrix, int imgW, int imgH, Interpolation_method interp)
//{
//	return true;
//}