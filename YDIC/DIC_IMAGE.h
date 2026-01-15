#pragma once

#ifndef _DICIMAGE_H_
#define _DICIMAGE_H_

#include <Eigen>
#include <Eigen/Core>
#include <cuda_runtime.h>
#include <opencv2/opencv.hpp>
#include <opencv2/imgproc.hpp>
#include <opencv2/core/eigen.hpp>
#include <fftw3.h>
#include <future>
#include <thread>
#include <atomic>
#include "../Format_Document.h"
#include "../ImageProcess/IP_feature_annotation.h"
#include <fstream>
#include <ipp.h>
#ifndef Q_MOC_RUN
#ifdef emit
#undef emit
#include <tbb/tbb.h>
#define emit
#else
#include <tbb/tbb.h>
#endif 
#endif 


#define EIGEN_USE_MKL_ALL
//在cuda和cpp中字节对齐不一致，请务必注意！！目前在其构建类里采用了alignas(32),但是没有成功将其改为32
//Matrix6f: cuda16/cpu16
//Matrix12f: cuda32/cpu16
typedef Eigen::Matrix<float, 6, 6> Matrix6f;
#ifdef Mixed_acu
typedef Eigen::Matrix<double, 6, 6> Matrix6d;
typedef Eigen::Matrix<double, 12, 12> Matrix12d;
#endif 
typedef Eigen::Matrix<float, 12, 12> Matrix12f;
typedef Eigen::Matrix<float, 6, 1> Vector6f;
typedef Eigen::Matrix<float, 4, 1> Vector4f;

#define Mem_Pool_Size 2048
struct Pixel_2D_struct_forHess
{
	int x;
	int y;
	bool valid;
	Pixel_2D_struct_forHess()
	{
		x = -1;
		y = -1;
		valid = false;
	}
};
struct Pixel_2D_struct
{
	int x;
	int y;
	Pixel_2D_struct(int dx = NAN, int dy = NAN)
	{
		x = dx;
		y = dy;
	}
};
struct Point_2D_struct_de
{
	float x;
	float y;
	float dx;
	float dy;
	float dt;
	float exx;
	float eyy;
	float exy;
	float e1;
	float e2;
	float time;
	Point_2D_struct_de(float xs = NAN, float ys = NAN, float dxs = NAN, float dys = NAN, float dts = NAN
		, float exxs = NAN, float eyys = NAN, float exys = NAN, float e1s = NAN, float e2s = NAN, float times = 0)
	{
		x = xs;
		y = ys;
		dx = dxs;
		dy = dys;
		dt = dts;
		time = times;
		exx = exxs;
		eyy = eyys;
		exy = exys;
		e1 = e1s;
		e2 = e2s;
	}
};
struct Point_3D_struct_de
{
	float x_view[MAX_DIC_VIEW], y_view[MAX_DIC_VIEW];
	float x;
	float y;
	float z;
	float dx;
	float dy;
	float dz;
	float dt;
	float exx;
	float eyy;
	float exy;
	float e1;
	float e2;
	float time;
	Point_3D_struct_de(float xs = NAN, float ys = NAN, float zs = NAN, float dxs = NAN, float dys = NAN, float dzs = NAN, float dts = NAN
		, float exxs = NAN, float eyys = NAN, float exys = NAN, float e1s = NAN, float e2s = NAN, float times = 0)
	{

		x = xs;
		y = ys;
		z = zs;
		dx = dxs;
		dy = dys;
		dz = dzs;
		dt = dts;
		exx = exxs;
		eyy = eyys;
		exy = exys;
		e1 = e1s;
		e2 = e2s;
		time = times;
	}
};

struct Point_2D_struct_line_alle
{
	float x = NAN;
	float y = NAN;
	float dx = NAN;
	float dy = NAN;
	float dt = NAN;
	float exx;
	float eyy;
	float exy;
	float e1;
	float e2;
	float time;
	float l;
	Point_2D_struct_line_alle(float xs = NAN, float ys = NAN, float dxs = NAN, float dys = NAN, float dts = NAN
		, float exxs = NAN, float eyys = NAN, float exys = NAN, float e1s = NAN, float e2s = NAN, float ls = NAN, float times = 0)
	{
		x = xs;
		y = ys;
		dx = dxs;
		dy = dys;
		dt = dts;
		time = times;
		exx = exxs;
		eyy = eyys;
		exy = exys;
		e1 = e1s;
		e2 = e2s;
		l = ls;
	}
};
struct Point_3D_struct_line_alle
{
	float x_view[MAX_DIC_VIEW], y_view[MAX_DIC_VIEW];
	float x;
	float y;
	float z;
	float dx;
	float dy;
	float dz;
	float dt;
	float exx;
	float eyy;
	float exy;
	float e1;
	float e2;
	float time;
	float l;
	Point_3D_struct_line_alle(float xs = NAN, float ys = NAN, float zs = NAN, float dxs = NAN, float dys = NAN, float dzs = NAN, float dts = NAN
		, float exxs = NAN, float eyys = NAN, float exys = NAN, float e1s = NAN, float e2s = NAN, float ls = NAN, float times = 0)
	{
		x = xs;
		y = ys;
		z = zs;
		dx = dxs;
		dy = dys;
		dz = dzs;
		dt = dts;
		exx = exxs;
		eyy = eyys;
		exy = exys;
		e1 = e1s;
		e2 = e2s;
		time = times;
		l = ls;
	}
};
struct Point_2D_struct_d
{
	float x;
	float y;
	float dx;
	float dy;
	float dt;
	float time;
	Point_2D_struct_d(float xs = NAN, float ys = NAN,float dxs = NAN, float dys = NAN, float dts = NAN, float times = 0)
	{
		x = xs;
		y = ys;
		dx = dxs;
		dy = dys;
		dt = dts;
		time = times;
	}
};
struct Point_3D_struct_d
{
	float x_view[MAX_DIC_VIEW], y_view[MAX_DIC_VIEW];
	float x;
	float y;
	float z;
	float dx;
	float dy;
	float dz;
	float dt;
	float time;
	Point_3D_struct_d(float xs = NAN, float ys = NAN, float zs = NAN, float dxs = NAN, float dys = NAN, float dzs = NAN, float dts = NAN, float times = 0)
	{
		x = xs;
		y = ys;
		z = zs;
		dx = dxs;
		dy = dys;
		dz = dzs;
		dt = dts;
		time = times;
	}
};
struct Point_2D_struct_line
{
	float x[2];
	float y[2];
	float dl;
	float dtheta;
	float l;
	float theta;
	float time;
	Point_2D_struct_line(std::vector<float> xs = {  }
		, std::vector<float> ys = {  }
		, float ls = NAN
		, float thetas = NAN
		, float dls = NAN
		, float dthetas = NAN, float times = 0)
	{
		l = ls;
		dl = dls;
		theta = thetas;
		dtheta = dthetas;
		if (xs.size() != 2)
		{
			for (int ii = 0; ii < 2; ii++)
			{
				x[ii] = NAN;
			}
		}
		else
		{
			for (int ii = 0; ii < 2; ii++)
			{
				x[ii] = xs[ii];
			}
		}

		if (ys.size() != 2)
		{
			for (int ii = 0; ii < 2; ii++)
			{
				y[ii] = NAN;
			}
		}
		else
		{
			for (int ii = 0; ii < 2; ii++)
			{
				y[ii] = ys[ii];
			}
		}
		time = times;
	}
};
struct Point_3D_struct_line
{
	float index_x[2][MAX_DIC_VIEW];
	float index_y[2][MAX_DIC_VIEW];
	float dl;
	float dthetax;
	float dthetay;
	float dthetaz;
	float l;
	float thetax;
	float thetay;
	float thetaz;
	float time;
	Point_3D_struct_line(
		float ls = NAN
		, float thetasx = NAN
		, float thetasy = NAN
		, float thetasz = NAN
		, float dls = NAN
		, float dthetasx = NAN
		, float dthetasy = NAN
		, float dthetasz = NAN, float times = 0)
	{
		l = ls;
		dl = dls;
		dthetax = dthetasx;
		dthetay = dthetasy;
		dthetaz = dthetasz;
		thetax = thetasx;
		thetay = thetasy;
		thetaz = thetasz;
		time = times;
	}
};
struct Point_2D_struct_line_all
{
	float x = NAN;
	float y = NAN;
	float dx = NAN;
	float dy = NAN;
	float dt = NAN;
	float time;
	float l;
	Point_2D_struct_line_all(float xs = NAN, float ys = NAN, float dxs = NAN, float dys = NAN, float dts = NAN, float ls = NAN , float times = 0)
	{
		x = xs;
		y = ys;
		dx = dxs;
		dy = dys;
		dt = dts;
		time = times;
		l = ls;
	}
};
struct Point_3D_struct_line_all
{
	float x_view[MAX_DIC_VIEW], y_view[MAX_DIC_VIEW];
	float x;
	float y;
	float z;
	float dx;
	float dy;
	float dz;
	float dt;
	float time;
	float l;
	Point_3D_struct_line_all(float xs = NAN, float ys = NAN, float zs = NAN, float dxs = NAN, float dys = NAN, float dzs = NAN, float dts = NAN, float ls = NAN, float times = 0)
	{
		x = xs;
		y = ys;
		z = zs;
		dx = dxs;
		dy = dys;
		dz = dzs;
		dt = dts;
		time = times;
		l = ls;
	}
};
struct Point_2D_struct
{
	float x;
	float y;
	Point_2D_struct(float dx = NAN, float dy = NAN)
	{
		x = dx;
		y = dy;
	}
};
struct Point_3D_struct
{
	float x;
	float y;
	float z;
	Point_3D_struct()
	{
		x = std::numeric_limits<float>::max();
		y = std::numeric_limits<float>::max();
		z = std::numeric_limits<float>::max();
	}
	Point_3D_struct(float dx,float dy,float dz)
	{
		x = dx;
		y = dy;
		z = dz;
	}
};
struct DIC_Simple_Result_2D_struct
{
	Point_2D_struct Cur_pixel;
	Point_2D_struct Displace_pixel;
	float NCC;
	int iter;
	bool valid_e;
	float error_e;
	float Exx, Eyy, Exy, E1, E2;
	DIC_Simple_Result_2D_struct()
	{
		iter = 0;
		valid_e = false;
		error_e = 0;
	}
};
struct DIC_Result_before_function_struct
{
	bool valid;
	Point_2D_struct Displace_pixel;
	float dvdp1, dvdp2, dudp1, dudp2;
	float dvdp3, dvdp4, dudp3, dudp4;
	float dvdp5, dudp5;
	DIC_Result_before_function_struct()
	{
		valid = false;
		Displace_pixel.x = 0;
		Displace_pixel.y = 0;
		dvdp1 = 0;
		dvdp2 = 0;
		dvdp3 = 0;
		dvdp4 = 0;
		dvdp5 = 0;
		dudp1 = 0;
		dudp2 = 0;
		dudp3 = 0;
		dudp4 = 0;
		dudp5 = 0;
	}
};
struct DIC_Result_2D_struct
{
	Point_2D_struct Cur_pixel;
	Point_2D_struct Displace_pixel;
	bool valid;
	float dvdp1, dvdp2, dudp1, dudp2;
	float dvdp3, dvdp4, dudp3, dudp4;
	float dvdp5, dudp5;
	float grad, C_LS, C_LS_ABS, NCC;
	float Exx, Eyy, Exy, E1, E2;
	bool valid_first;
	bool valid_e;
	float error_e;
	int iter;
	DIC_failed_type error_type;
	DIC_Result_2D_struct()
	{
		valid = false;
		valid_first = false;
		valid_e = false;
		error_e = 0;
		dvdp1 = 0;
		dvdp2 = 0;
		dvdp3 = 0;
		dvdp4 = 0;
		dvdp5 = 0;
		dudp1 = 0;
		dudp2 = 0;
		dudp3 = 0;
		dudp4 = 0;
		dudp5 = 0;
		NCC = 0;
	}
};

struct DIC_Result_2D_struct_point {
	Point_2D_struct Index_pixel;
	Point_2D_struct Cur_pixel;
	Point_2D_struct Displace_pixel;
	bool valid;
	float dvdp1, dvdp2, dudp1, dudp2;
	float dvdp3, dvdp4, dudp3, dudp4;
	float dvdp5, dudp5;
	float NCC;
	DIC_Result_2D_struct_point()
	{
		valid = false;
		dvdp1 = 0;
		dvdp2 = 0;
		dvdp3 = 0;
		dvdp4 = 0;
		dvdp5 = 0;
		dudp1 = 0;
		dudp2 = 0;
		dudp3 = 0;
		dudp4 = 0;
		dudp5 = 0;
		NCC = 0;
	}
};

struct DIC_Result_before_function_struct_3D
{
	Point_3D_struct Cur_xyz;
	Eigen::Matrix3f R;
	Eigen::Vector3f T;
	bool valid;
	bool valid_d;
	bool valid_n;
	bool valid_number;
	DIC_Result_before_function_struct bef[MAX_DIC_VIEW];
	DIC_Result_before_function_struct_3D()
	{
		valid = false;
		valid_d = false;
		valid_n = false;
		valid_number = false;
	}
};

struct DIC_Simple_Result_2D_struct_view
{
	Point_2D_struct Cur_pixel;
	float NCC;
	int iter;
	DIC_Simple_Result_2D_struct_view()
	{
		iter = 0;
	}
};

struct DIC_Simple_Result_3D_struct
{
	Point_2D_struct Displace_pixel;
	Point_3D_struct Cur_xyz;
	Point_3D_struct Displace_xyz;
	DIC_Simple_Result_2D_struct_view View[MAX_DIC_VIEW];
	float NCC_2d, NCC_3d;
	int Iter_2d, Iter_3d;
	bool valid_e;
	bool valid;
	bool valid_d;
	float error_e;
	float Exx, Eyy, Exy, E1, E2;
	DIC_Simple_Result_3D_struct()
	{
		valid_e = false;
		valid_d = false;
		valid = false;
		error_e = 0;
	}
};
struct DIC_Result_3D_struct
{
	Point_3D_struct Cur_xyz;
	Point_3D_struct Displace_xyz;
	Point_3D_struct Cur_xyz_n;
	DIC_Result_2D_struct View[MAX_DIC_VIEW];
	float Exx, Eyy, Exy, E1, E2;
	bool valid_e;
	bool valid;
	bool valid_d;
	bool valid_n;
	bool valid_number;
	float error_e;
	float NCC_2d, NCC_3d;
	int Iter_2d, Iter_3d;
	DIC_Result_3D_struct()
	{
		valid_n = false;
		valid_number = false;
		valid_e = false;
		valid_d = false;
		valid = false;
		error_e = 0;
		NCC_2d = 0;
		NCC_3d = 0;
	}
};

struct DIC_Result_3D_struct_point
{
	Point_3D_struct Ref_xyz;
	Point_3D_struct Cur_xyz;
	Point_3D_struct Displace_xyz;
	DIC_Result_2D_struct_point View[MAX_DIC_VIEW];
	bool valid;
	bool valid_d;
	bool valid_ref;
	float NCC_2d, NCC_3d;
	DIC_Result_3D_struct_point()
	{
		valid_d = false;
		valid = false;
		valid_ref = false;
		NCC_2d = 0;
		NCC_3d = 0;
	}
};
struct Sind_struct
{
	Pixel_2D_struct pos;
	Pixel_2D_struct pos_view;
	DIC_Result_2D_struct dic_p;
	bool valid;
	Eigen::MatrixXf Update_map;
	Eigen::MatrixXf Ref_map;
	Eigen::MatrixXf Dis_map;
	Sind_struct()
	{
		valid = false;
	}
};

struct Sind_struct_3d
{
	Pixel_2D_struct pos;
	Pixel_2D_struct pos_view[MAX_DIC_VIEW];
	DIC_Result_2D_struct dicp[MAX_DIC_VIEW];
	float dis_ep[MAX_DIC_VIEW];
	bool valid[MAX_DIC_VIEW];
	bool valid_all;
	Eigen::MatrixXf Ref_map[MAX_DIC_VIEW];
	Eigen::MatrixXf Update_map[MAX_DIC_VIEW];
	Eigen::MatrixXf Dis_map[MAX_DIC_VIEW];
	Sind_struct_3d()
	{
		valid_all = false;
		for (int ii = 0; ii < MAX_DIC_VIEW; ii++)
		{
			dis_ep[ii] = 0;
			valid[ii] = false;
		}
	}
};
struct alignas(32) Hess_struct
{
#ifdef Mixed_acu
	Matrix6d Hess_mat;
	Matrix6d Hess_mat_inv;
#else
	Matrix6f Hess_mat;
	Matrix6f Hess_mat_inv;
#endif 
	bool valid;
	float mean_val;
	float dev_val;
	Hess_struct()
	{
		valid = false;
	}
}; 
struct alignas(32) Hess_struct2
{
#ifdef Mixed_acu
	Matrix12d Hess_mat;
	Matrix12d Hess_mat_inv;
#else
	Matrix12f Hess_mat;
	Matrix12f Hess_mat_inv;
#endif 

	bool valid;
	float mean_val;
	float dev_val;
	Hess_struct2()
	{
		valid = false;
	}
};
struct Mean_struct
{
	bool valid;
	float mean_val;
	Mean_struct()
	{
		valid = false;
	}
};
struct Matrix66
{
	float InterpCoef_mat[6][6];

	__host__ __device__ Matrix66()
	{
		for (int i = 0; i < 6; ++i)
		{
			for (int j = 0; j < 6; ++j)
			{
				InterpCoef_mat[i][j] = 0.0f;
			}
		}
	}

	__host__ __device__ float& operator()(int i, int j)
	{
		return InterpCoef_mat[i][j];
	}

	__host__ __device__ const float& operator()(int i, int j) const
	{
		return InterpCoef_mat[i][j];
	}
};
struct InterpCoef_struct
{
	Matrix6f InterpCoef_mat; // 将矩阵类型改为 float[6][6]
	bool valid;
	InterpCoef_struct()
	{
		valid = false;
	}
};

extern "C" bool Get_Bicvar_gpu_float(float* Img, InterpCoef_struct * bic_matrix, int imgW, int imgH, Interpolation_method interp);
//extern "C" bool Get_Mean_float(float* Img, Mean_struct * mean_matrix, int imgW, int imgH,
//	int window_R, int Step_Length, Window_Cross_type cross);
extern "C" bool Get_Hess_gpu_float(float* Img, InterpCoef_struct* bic_matrix, std::vector<Hess_struct*> hess_matrix,
	std::vector<Pixel_2D_struct_forHess*> pool_index, Window_Cross_type cross
	, int imgW, int imgH, int window_R);
extern "C" bool Get_Hess2_gpu_float(float* Img, InterpCoef_struct* bic_matrix, std::vector<Hess_struct2*> hess_matrix,
	std::vector<Pixel_2D_struct_forHess*> pool_index, Window_Cross_type cross
	, int imgW, int imgH, int window_R);

namespace DIC
{

	class Image2D_Result
	{
	public:
		int height, width;
		int valid_points = 0;
		bool need_stop = false;
		int interval = 1;
		int interval_N = 1;
		unsigned short pool_index_eg = 0;
		unsigned short mem_index_eg = 0;
		unsigned short pool_index_bf = 0;
		unsigned short mem_index_bf = 0;
		bool** pm_mat = nullptr;
		unsigned short** pool_mat = nullptr;
		unsigned short** mem_mat = nullptr;
		bool** pm_mat_bf = nullptr;
		unsigned short** pool_mat_bf = nullptr;
		unsigned short** mem_mat_bf = nullptr;
		std::vector<DIC_Result_before_function_struct*> before_mat_pool;
		std::vector<DIC_Result_2D_struct*> eg_mat_pool;

		bool at_result_valid(int pp, int qq);
		bool at_result_before_valid(int pp, int qq);
		void alloc_mem_result_and_before_vec(const std::vector<PointIEx>& points);
		Image2D_Result();
		Image2D_Result(int width, int height);
		float check_valid(int x, int y, int mode, double th = 1);
		void set(int width, int height);
		DIC_Result_2D_struct& at_result(int pp, int qq);
		DIC_Result_before_function_struct& at_result_befero(int pp, int qq);
		void Delete2D_Result();
		Image2D_Result(const Image2D_Result& other);
		Image2D_Result& operator=(const Image2D_Result& other);
		void quick_copy(const Image2D_Result& other);
		~Image2D_Result();
	private:
		std::mutex alloc_mutex;
	};

	class Image3D_Result
	{
	public:
		int height, width;
		int valid_points = 0;
		bool need_stop = false;
		int interval = 1;
		int interval_N = 1;
		unsigned short pool_index_eg = 0;
		unsigned short mem_index_eg = 0;
		unsigned short pool_index_bf = 0;
		unsigned short mem_index_bf = 0;
		bool** pm_mat = nullptr;
		unsigned short** pool_mat = nullptr;
		unsigned short** mem_mat = nullptr;
		bool** pm_mat_bf = nullptr;
		unsigned short** pool_mat_bf = nullptr;
		unsigned short** mem_mat_bf = nullptr;
		Image3D_Result();
		Image3D_Result(int width, int height);
		float check_valid(int x, int y, int mode, double th = 1);
		float check_valid_view(int x, int y, int view, int mode);
		void set(int width, int height);
		bool at_result_valid(int pp, int qq);
		bool at_result_before_valid(int pp, int qq);
		//DIC_Result_3D_struct* at_result_ptr(int pp, int qq);
		//DIC_Result_before_function_struct_3D* at_result_befero_ptr(int pp, int qq);
		DIC_Result_3D_struct& at_result(int pp, int qq);
		DIC_Result_before_function_struct_3D& at_result_befero(int pp, int qq);
		void Delete3D_Result();
		Image3D_Result(const Image3D_Result& other);
		Image3D_Result& operator=(const Image3D_Result& other);
		void quick_copy(const Image3D_Result& other);

		std::vector<DIC_Result_before_function_struct_3D*> before_mat_pool;
		std::vector<DIC_Result_3D_struct*> eg_mat_pool;
		void alloc_mem_result_and_before_vec(const std::vector<PointIEx>& points);
		~Image3D_Result();
	private:
		std::mutex alloc_mutex;
	};

	class Image2D_Mean
	{
	public:
		int height, width;
		Mean_struct** eg_mat = nullptr;
		Image2D_Mean();
		Image2D_Mean(int width, int height);
		void Set(int width, int height);
		Image2D_Mean(const Image2D_Mean& other);
		Image2D_Mean& operator=(const Image2D_Mean& other);
		void Delete2D_Mean();
		~Image2D_Mean();
	};

	class Image2D_Hess
	{
	public:
		int height, width;

		bool valid_1 = false;
		bool valid_2 = false;
		unsigned short pool_index_1 = 0;
		unsigned short mem_index_1 = 0;
		unsigned short pool_index_2 = 0;
		unsigned short mem_index_2 = 0;
		bool** pm_mat_1 = nullptr;
		unsigned short** pool_mat_1 = nullptr;
		unsigned short** mem_mat_1 = nullptr;
		bool** pm_mat_2 = nullptr;
		unsigned short** pool_mat_2 = nullptr;
		unsigned short** mem_mat_2 = nullptr;
		std::vector<Hess_struct*> eg_mat_pool_1;
		std::vector<Hess_struct2*> eg_mat_pool_2;
		std::vector<Pixel_2D_struct_forHess*> eg_mat_loc_1;
		std::vector<Pixel_2D_struct_forHess*> eg_mat_loc_2;
		Image2D_Hess();
		Image2D_Hess(int width, int height, DIC_order Or);
		void Set(int width, int height, DIC_order Or);

		bool hess_valid();
		bool hess2_valid();
		bool at_hess_valid(int pp, int qq);
		bool at_hess2_valid(int pp, int qq);
		void alloc_mem_hess(int pp, int qq);
		void alloc_mem_hess2(int pp, int qq);
		Image2D_Hess(const Image2D_Hess& other);
		Image2D_Hess& operator=(const Image2D_Hess& other);
		//Hess_struct*& at_hess_ptr(int pp, int qq);
		//Hess_struct2*& at_hess2_ptr(int pp, int qq);
		Hess_struct& at_hess(int pp, int qq);
		Hess_struct2& at_hess2(int pp, int qq);
		//Hess_struct** get_hess_ptr()const;
		//Hess_struct2** get_hess2_ptr()const;
		void Delete2D_Hess();
		~Image2D_Hess();
	private:
		std::mutex alloc_mutex;
	};

	class Image2D_InterpCoef
	{
	public:
		int height, width;
		InterpCoef_struct** eg_mat = nullptr;
		bool** valid_mat = nullptr;
		Image2D_InterpCoef();
		Image2D_InterpCoef(int width, int height, bool eg = true);
		void Set(int width, int height, bool eg = true);
		Image2D_InterpCoef(const Image2D_InterpCoef& other);
		Image2D_InterpCoef& operator=(const Image2D_InterpCoef& other);
		void Reset_InterpCoef(int width, int height);
		void Delete2D_InterpCoef();
		~Image2D_InterpCoef();
	};

	class Image2D_Mask
	{
	public:
		int height, width;

		Eigen::MatrixXf eg_mat;
		cv::Rect roi_mat;
		Image2D_Mask();
		Image2D_Mask(int width, int height);
		Image2D_Mask(int width, int height, int point_x_begin, int point_x_end
			, int point_y_begin, int point_y_end);
		Image2D_Mask(std::string file_path, int gray_value, bool valid_mode = true);
		Image2D_Mask(cv::Mat image_mat, int gray_value, bool valid_mode = true);
		~Image2D_Mask() = default;

		void load(std::string file_path);
	};
	class Image2D
	{
	public:
		int height, width;
		std::string file_path;

		bool need_stop = false;
		bool finished_hess = false;
		bool finished_inter = false;
		cv::Mat cv_mat;
		cv::Mat cv_mat_float;
		Eigen::MatrixXf eg_mat;
		Eigen::MatrixXf eg_mat_fft;
		Image2D_Mask mask_mat_ref = Image2D_Mask(0, 0);
		Image2D_Mask mask_mat = Image2D_Mask(0, 0);
		Image2D_Hess hess_mat;
		//Image2D_Mean mean_mat;
		void set(int width, int height);
		Image2D_InterpCoef interpcoef_mat;
		Image_Struct imag_info;
		size_t ms_point = 0;
		Image2D();
		//Image2D(int width, int height, Image_Struct imag_infos = Image_Struct(), DIC_Params Dp = DIC_Params());
		Image2D(std::string file_path, DIC_Params Dp = DIC_Params());
		Image2D(std::string file_path, size_t file_path_point, Image_Struct imag_infos = Image_Struct(), DIC_Params Dp = DIC_Params());
		Image2D(cv::Mat image_mat, Image_Struct imag_infos = Image_Struct(), DIC_Params Dp = DIC_Params());
		~Image2D();


		void load_msdatainfo(std::string file_pat, DIC_Params Dp);
		void load_msdatainfo(std::string file_pat);
		void load_msdata(std::string file_path, size_t point, Image_Struct imag_infos, DIC_Params Dp);
		void load_msdata(std::string file_path, size_t point, Image_Struct imag_infos);
		void load(std::string file_pat, DIC_Params Dp);
		void load(std::string file_pat);
		void load(std::shared_ptr<unsigned char> data_ptr, int width, int height, Image_Struct imag_infos = Image_Struct());
		void SetDICparam(DIC_Params dp);
		DIC_Params GetDICparam();
		void SetMask(Image2D_Mask mask_ref, Image2D_Mask mask);
		bool perform_hess();
		bool perform_interpcoef(bool cal_now = true);
		bool perform_interpcoef_for_ref();
		//bool perform_mean_value();
		bool load_valid_image = false;
		void get_bicvar_pixel(int pp, int qq, Interpolation_method interp);
		float get_mean_pixel(int pp, int qq);


		// 
		//fftwf_plan planner_cols = nullptr;
		//fftwf_plan planner_rows = nullptr;
		//fftwf_plan planner_cols_inv = nullptr;
		//fftwf_plan planner_rows_inv = nullptr;
		float* base_cols_value = nullptr;
		float* base_rows_value = nullptr; 
		int base_cols_value_length = 0;
		int base_rows_value_length = 0;
		void copy_fftwplan(Image2D* other);

	private:
		DIC_Params DIC_P; 
		//void get_fft(Eigen::MatrixXf* value_mat, Eigen::MatrixXf* value_mat_fft);
		void get_fft_ipp(Eigen::MatrixXf* value_mat, Eigen::MatrixXf* value_mat_fft);
		void get_bicvar();
		void get_hess();
		void get_hess2();
		void get_bicvar_gpu();
		void get_hess_gpu();
		void get_hess2_gpu();
		static void get_hess_pixel(Eigen::MatrixXf* value_mat, int pixel_x, int pixel_y, Image2D_InterpCoef* bic_var, int window_R, Eigen::MatrixXf Cross_matrix, int Num_weight, Image2D_Hess* hess);
		static void get_hess_pixel2(Eigen::MatrixXf* value_mat, int pixel_x, int pixel_y, Image2D_InterpCoef* bic_var, int window_R, Eigen::MatrixXf Cross_matrix, int Num_weight, Image2D_Hess* hess);
		
		void get_statistic(Eigen::MatrixXf* value_mat, int window_R, Image2D_Mean* hess, Window_Cross_type cross);
		//void get_statistic_gpu(Eigen::MatrixXf* value_mat, int window_R, Image2D_Mean* hess, Window_Cross_type cross);
		float kahanSum_float(std::vector<float> nums);
		static void process_fft_on_rows_tbb(
			float* fft_data,
			const float* base_rows_value,
			int rows,
			int cols); 
		static void process_fft_on_cols_tbb(
			float* fft_data,
			const float* base_cols_value,
			int rows,
			int cols
		);
;	};

}

#endif
