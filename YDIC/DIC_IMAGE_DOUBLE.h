#pragma once


#ifndef _DICIMAGEdouble_H_
#define _DICIMAGEdouble_H_

#include <Eigen>
#include <opencv2/opencv.hpp>
#include <opencv2/core/eigen.hpp>
#include <fftw3.h>
#include "../Format_Document.h"
typedef Eigen::Matrix<double, 6, 6> Matrix6d;
typedef Eigen::Matrix<double, 12, 12> Matrix12d;
typedef Eigen::Matrix<double, 6, 1> Vector6d;
typedef Eigen::Matrix<double, 4, 1> Vector4d;
#define MAX_DIC_VIEW 4
struct Pixel_2D_struct_double
{
	int x;
	int y;
	Pixel_2D_struct_double(int dx = NAN, int dy = NAN)
	{
		x = dx;
		y = dy;
	}
};

struct Point_2D_struct_double
{
	double x;
	double y;
	Point_2D_struct_double(double dx = NAN, double dy = NAN)
	{
		x = dx;
		y = dy;
	}
};

struct Point_3D_struct_double
{
	double x;
	double y;
	double z;
	Point_3D_struct_double()
	{
		x = std::numeric_limits<double>::max();
		y = std::numeric_limits<double>::max();
		z = std::numeric_limits<double>::max();
	}
};

struct DIC_Result_before_function_struct_double
{
	bool valid;
	Point_2D_struct_double Displace_pixel;
	double dvdp1, dvdp2, dudp1, dudp2;
	double dvdp3, dvdp4, dudp3, dudp4;
	double dvdp5, dudp5;
	DIC_Result_before_function_struct_double()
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
struct DIC_Simple_Result_2D_struct_double
{
	Point_2D_struct_double Cur_pixel;
	Point_2D_struct_double Displace_pixel;
	double NCC;
	int iter;
	bool valid_e;
	double error_e;
	double Exx, Eyy, Exy;
	DIC_Simple_Result_2D_struct_double()
	{
		iter = 0;
		valid_e = false;
		error_e = 0;
	}
};
struct DIC_Result_2D_struct_double
{
	Point_2D_struct_double Cur_pixel;
	Point_2D_struct_double Displace_pixel;
	bool valid;
	double dvdp1, dvdp2, dudp1, dudp2;
	double dvdp3, dvdp4, dudp3, dudp4;
	double dvdp5, dudp5;
	double grad, C_LS, C_LS_ABS, NCC;
	double Exx, Eyy, Exy;
	bool valid_first;
	bool valid_e;
	double error_e;
	int iter;
	DIC_failed_type error_type;
	DIC_Result_2D_struct_double()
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
	}
};


struct DIC_Result_before_function_struct_3D_double
{
	Point_3D_struct_double Cur_xyz;
	bool valid;
	DIC_Result_before_function_struct_double bef[MAX_DIC_VIEW];
	DIC_Result_before_function_struct_3D_double()
	{
		valid = false;
	}
};
struct DIC_Simple_Result_3D_struct_double
{
	Point_3D_struct_double Cur_xyz;
	Point_3D_struct_double Displace_xyz;
	double NCC_2d, NCC_3d;
	int Iter_2d, Iter_3d;
	bool valid_e;
	bool valid;
	bool valid_d;
	double error_e;
	double Exx, Eyy, Ezz, Exy, Eyz, Exz;
	DIC_Simple_Result_3D_struct_double()
	{
		valid_e = false;
		valid_d = false;
		valid = false;
		error_e = 0;
	}
};
struct DIC_Result_3D_struct_double
{
	Point_3D_struct_double Cur_xyz;
	Point_3D_struct_double Displace_xyz;
	DIC_Result_2D_struct_double View[MAX_DIC_VIEW];
	double Exx, Eyy, Ezz, Exy, Eyz, Exz;
	bool valid_e;
	bool valid;
	bool valid_d;
	double error_e;
	double NCC_2d, NCC_3d;
	int Iter_2d, Iter_3d;
	DIC_Result_3D_struct_double()
	{
		valid_e = false;
		valid_d = false;
		valid = false;
		error_e = 0;
	}
};

struct Sind_struct_double
{
	Pixel_2D_struct_double pos;
	Pixel_2D_struct_double pos_view;
	DIC_Result_2D_struct_double dic_p;
	int index;
	bool valid;
	Sind_struct_double()
	{
		index = 0;
		valid = false;
	}
};

struct Hess_struct_double
{
	Matrix6d Hess_mat;
	Matrix6d Hess_mat_inv;
	bool valid;
	double mean_val;
	double dev_val;
	Hess_struct_double()
	{
		valid = false;
	}
};
struct Hess_struct2_double
{
	Matrix12d Hess_mat;
	Matrix12d Hess_mat_inv;
	bool valid;
	double mean_val;
	double dev_val;
	Hess_struct2_double()
	{
		valid = false;
	}
};
struct Mean_struct_double
{
	bool valid;
	double mean_val;
	Mean_struct_double()
	{
		valid = false;
	}
};
struct InterpCoef_struct_double
{
	Matrix6d InterpCoef_mat;
	bool valid;
	InterpCoef_struct_double()
	{
		valid = false;
	}
};

extern "C" bool Get_Hess_and_Bicvar_gpu_double(double* Img, double* mask_matrix, Hess_struct_double * hess_matrix, InterpCoef_struct_double * bic_matrix
	, int imgW, int imgH, int window_R, int Step_Length, Window_Cross_type cross, Interpolation_method interp);
extern "C" bool Get_Bicvar_gpu_double(double* Img, InterpCoef_struct_double * bic_matrix, int imgW, int imgH, Interpolation_method interp);
extern "C" bool Get_Mean_double(double* Img, Mean_struct_double * mean_matrix, int imgW, int imgH,
	int window_R, int Step_Length, Window_Cross_type cross);

namespace DIC_DOUBLE
{

	class Image2D_Result_double
	{
	public:
		int height, width;
		int valid_points = 0;
		bool need_stop = false;
		DIC_Result_2D_struct_double** eg_mat = nullptr;
		DIC_Result_before_function_struct_double** before_mat = nullptr;
		Image2D_Result_double();
		Image2D_Result_double(int width, int height);
		double check_valid(int x, int y, int mode, double th = 1);
		void set(int width, int height);
		void Delete2D_Result();
		Image2D_Result_double(const Image2D_Result_double& other);
		Image2D_Result_double& operator=(const Image2D_Result_double& other);
		~Image2D_Result_double();
	};

	class Image3D_Result_double
	{
	public:
		int height, width;
		int valid_points = 0;
		bool need_stop = false;
		DIC_Result_3D_struct_double** eg_mat = nullptr;
		DIC_Result_before_function_struct_3D_double** before_mat = nullptr;
		Image3D_Result_double();
		Image3D_Result_double(int width, int height);
		double check_valid(int x, int y, int mode, double th = 1);
		void set(int width, int height);
		void Delete3D_Result();
		Image3D_Result_double(const Image3D_Result_double& other);
		Image3D_Result_double& operator=(const Image3D_Result_double& other);
		~Image3D_Result_double();
	};

	class Image2D_Mean_double
	{
	public:
		int height, width;
		Mean_struct_double** eg_mat = nullptr;
		Image2D_Mean_double();
		Image2D_Mean_double(int width, int height);
		Image2D_Mean_double(const Image2D_Mean_double& other);
		Image2D_Mean_double& operator=(const Image2D_Mean_double& other);
		void Delete2D_Mean();
		~Image2D_Mean_double();
	};

	class Image2D_Hess_double
	{
	public:
		int height, width;
		int height_in, width_in;
		int step;
		Image2D_Hess_double();
		Image2D_Hess_double(int width, int height, int step, DIC_order Or);
		Image2D_Hess_double(const Image2D_Hess_double& other);
		Image2D_Hess_double& operator=(const Image2D_Hess_double& other);
		Hess_struct_double& at_hess(int pp, int qq);
		Hess_struct2_double& at_hess2(int pp, int qq);
		Hess_struct_double* get_hess_ptr()const;
		Hess_struct2_double* get_hess2_ptr()const;
		void Delete2D_Hess();
		~Image2D_Hess_double();
	private:
		Hess_struct_double** eg_mat = nullptr;
		Hess_struct2_double** eg_mat2 = nullptr;
	};

	class Image2D_InterpCoef_double
	{
	public:
		int height, width;
		InterpCoef_struct_double** eg_mat = nullptr;
		Image2D_InterpCoef_double();
		Image2D_InterpCoef_double(int width, int height);
		Image2D_InterpCoef_double(const Image2D_InterpCoef_double& other);
		Image2D_InterpCoef_double& operator=(const Image2D_InterpCoef_double& other);
		void Delete2D_InterpCoef();
		~Image2D_InterpCoef_double();
	};

	class Image2D_Mask_double
	{
	public:
		int height, width;

		Eigen::MatrixXd eg_mat;
		cv::Rect roi_mat;
		Image2D_Mask_double();
		Image2D_Mask_double(int width, int height);
		Image2D_Mask_double(int width, int height, int point_x_begin, int point_x_end
			, int point_y_begin, int point_y_end);
		Image2D_Mask_double(std::string file_path, int gray_value, bool valid_mode = true);
		Image2D_Mask_double(cv::Mat image_mat, int gray_value, bool valid_mode = true);
		~Image2D_Mask_double() = default;

		void load(std::string file_path);
	};
	class Image2D_double
	{
	public:
		int height, width;
		std::string file_path;

		cv::Mat cv_mat;
		Eigen::MatrixXd eg_mat;
		Image2D_Mask_double mask_mat;
		Image2D_Hess_double hess_mat;
		Image2D_Mean_double mean_mat;
		void set(int width, int height);
		Image2D_InterpCoef_double interpcoef_mat;
		Image2D_double(int width, int height, DIC_Params Dp = DIC_Params());
		Image2D_double(std::string file_path, DIC_Params Dp = DIC_Params());
		Image2D_double(cv::Mat image_mat, DIC_Params Dp = DIC_Params());
		~Image2D_double();

		void load(std::string file_path);
		void SetDICparam(DIC_Params dp);
		DIC_Params GetDICparam();
		void SetMask(Image2D_Mask_double mask);
		bool perform_hess();
		bool perform_interpcoef();
		bool perform_mean_value();
		bool load_valid_image = false;

	private:
		DIC_Params DIC_P;
		static void get_bicvar(Eigen::MatrixXd* value_mat, Interpolation_method interp, Image2D_InterpCoef_double* bic_var);
		static void get_hess(Eigen::MatrixXd* value_mat, Image2D_InterpCoef_double* bic_var, Image2D_Mask_double* mask, int window_R, int Step_Length, Window_Cross_type cross, Interpolation_method interp, Image2D_Hess_double* hess);
		static void get_hess2(Eigen::MatrixXd* value_mat, Image2D_InterpCoef_double* bic_var, Image2D_Mask_double* mask, int window_R, int Step_Length, Window_Cross_type cross, Interpolation_method interp, Image2D_Hess_double* hess);
		static void get_hess_pixel(Eigen::MatrixXd* value_mat, int pixel_x, int pixel_y, Image2D_InterpCoef_double* bic_var, Image2D_Mask_double* mask, int window_R, int Step_Length, Eigen::MatrixXd Cross_matrix, int Num_weight, Image2D_Hess_double* hess);
		static void get_hess_pixel2(Eigen::MatrixXd* value_mat, int pixel_x, int pixel_y, Image2D_InterpCoef_double* bic_var, Image2D_Mask_double* mask, int window_R, int Step_Length, Eigen::MatrixXd Cross_matrix, int Num_weight, Image2D_Hess_double* hess);
		
		static void get_statistic(Eigen::MatrixXd* value_mat, int window_R, Image2D_Mean_double* hess, Window_Cross_type cross);
		static void get_bicvar_gpu(Eigen::MatrixXd* value_mat, Interpolation_method interp, Image2D_InterpCoef_double* bic_var);
		static void get_hess_gpu(Eigen::MatrixXd* value_mat, Image2D_InterpCoef_double* bic_var, Image2D_Mask_double* mask, int window_R, int Step_Length, Image2D_Hess_double* hess);
		static void get_statistic_gpu(Eigen::MatrixXd* value_mat, int window_R, Image2D_Mean_double* hess, Window_Cross_type cross);
		static void get_hess_and_bicvar_gpu(Eigen::MatrixXd* value_mat, Image2D_Mask_double* mask, int window_R, int Step_Length, Window_Cross_type cross, Interpolation_method interp, Image2D_Hess_double* hess, Image2D_InterpCoef_double* bicvar_mat);
		double kahanSum_double(std::vector<double> nums);
	};

}

#endif
