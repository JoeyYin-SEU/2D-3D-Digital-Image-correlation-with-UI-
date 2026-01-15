#pragma once
#include "DIC_IMAGE.h"
#include "blockingconcurrentqueue.h" 
#include "concurrentqueue.h" 
#include <atomic>
#include <iostream>
#include <emmintrin.h> 
#include <immintrin.h> 
#include <algorithm>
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

#define MAX_STRIDE 0.25
//extern "C" bool Calculation_initial_gpu_float(float* Img_ref, float* Img_cur, float* mask_matrix,
//	float* mean_matrix_ref, float* mean_matrix_cur, DIC_Result_2D_struct * Img_result, 
//	int imgW, int imgH, int window_R, int search_R, float Min_corr, Window_Cross_type cross);
//extern "C" bool calculation_icgn_gpu_float(float* Img_ref, float* Img_cur, Hess_struct * hess_ref, InterpCoef_struct * bic_ref, InterpCoef_struct * bic_cur,
//	DIC_Result_2D_struct * Img_result, int imgW, int imgH, int window_R, int search_R, float Min_corr, float Min_error, Mean_struct * Cur_Image_mean,
//	float stop_g = 1e-6, int max_iter = 100, Window_Cross_type cross = Window_Cross_type::Circle_type, Interpolation_method interp = Interpolation_method::Quintic_Interpolation);

struct Task {
	Pixel_2D_struct current;
	Pixel_2D_struct parent;  // 新增父像素信息
};

namespace DIC
{
	class DIC_algorithm
	{
	public:
		static void calculation_2D_global(Image2D* Ref_Image, Image2D* Cur_Image, std::vector<Sind_struct>& Sind,
			Image2D_Result* Result_Image, DIC_Params params, bool has_line, long long* milliseconds, long long* cos_Time
			, bool has_calibra = false, Camera_params param = Camera_params());
		static void calculation_2D_global_point(Image2D* Ref_Image, Image2D* Cur_Image, std::vector<Sind_struct>& Sind,
			std::vector<DIC_Result_2D_struct_point>* Result_Image, DIC_Params params, long long* milliseconds
			, long long* cos_Time, bool has_calibra = false, Camera_params param = Camera_params());		
		static void calculation_2D_global_point_vector(Image2D* Ref_Image, std::vector<Image2D*> Cur_Image, std::vector<Sind_struct>& Sind,
			std::vector<DIC_Result_2D_struct_point>* Result_Image, std::vector<std::vector<DIC_Result_2D_struct_point>>& Result_Image_vector,
			DIC_Params params, long long* milliseconds
			, long long* cos_Time, bool has_calibra = false, Camera_params param = Camera_params());
		static void calculation_3D_global(Image2D* Ref_Image, std::vector<Image2D*> Cur_Image_view,
			std::vector<Camera_params> param, int view_number, std::vector<Sind_struct_3d>& Sind,
			Image3D_Result* Result_Image, DIC::Image2D_Result* result_2d_flag
			, DIC_Params params, bool first_frame, long long* milliseconds, long long* cos_Time);
		static void calculation_3D_global_point(Image2D* Ref_Image, std::vector<Image2D*> Cur_Image_view,
			std::vector<Camera_params> param, int view_number, std::vector<Sind_struct_3d>& Sind,
			std::vector<DIC_Result_3D_struct_point>* Result_Image,
			DIC_Params params, bool first_frame, long long* milliseconds, long long* cos_Time);
		static void calculation_3D_global_point_vector(Image2D* Ref_Image, std::vector<std::vector<Image2D*>> Cur_Image_view,
			std::vector<Camera_params> param, int view_number, std::vector<Sind_struct_3d>& Sind,
			std::vector<DIC_Result_3D_struct_point>* Result_Image, std::vector<std::vector<DIC_Result_3D_struct_point>>* Result_Image_vector,
			DIC_Params params, bool first_frame, long long* milliseconds, long long* cos_Time);
		static void calculation_2D_global_view(Image2D* Ref_Image, Image2D* Cur_Image, std::vector<Sind_struct_3d>& Sind,
			Image2D_Result* Result_Image, DIC_Params params, long long* milliseconds, long long* cos_Time);
		static void calculation_3D_global_view(Image2D* Ref_Image, Image2D* Cur_Image, bool first_frame, Camera_params param_L
			, Camera_params param_R, std::vector<Sind_struct_3d>& Sind, int view_index,
			Image2D_Result* Result_Image, DIC_Params params, long long* milliseconds, long long* cos_Time);
	private:
		static void calculation_sind_pixel(Image2D* Ref_Image, Image2D* Cur_Image, Image2D_Result* Result_Image
			, Sind_struct& sind_now, const Eigen::MatrixXf& Cross_matrix, const int& Num_weight, const DIC_Params& params);
		static void calculation_sind_pixel_3d(Image2D* Ref_Image, Image2D* Cur_Image, Image2D_Result* Result_Image
			, Sind_struct_3d& sind_now, int view_number, const Eigen::MatrixXf& Cross_matrix, const int& Num_weight, const DIC_Params& params);

		static void calculation_sind_pixel_point(Image2D* Ref_Image, Image2D* Cur_Image, DIC_Result_2D_struct_point* Result_Image
			, Sind_struct& sind_now, const Eigen::MatrixXf& Cross_matrix, const int& Num_weight, const DIC_Params& params);
		static void calculation_sind_pixel_3d_point(Image2D* Ref_Image, Image2D* Cur_Image, DIC_Result_2D_struct_point* Result_Image
			, Sind_struct_3d& sind_now, int view_number, const Eigen::MatrixXf& Cross_matrix, const int& Num_weight, const DIC_Params& params);

		static void calculation_initial_pixel_point(Image2D* Ref_Image, Image2D* Cur_Image, DIC_Result_2D_struct_point* Result_Image
			, int point_x, int point_y, Eigen::MatrixXf Cross_matrix, int Num_weight, DIC_Params params);

		static void calculation_initial_pixel_view(Image2D* Ref_Image, Image2D* Cur_Image
			, const Camera_params& param_L, const Camera_params& param_R
			, const Eigen::MatrixXf& Proj, const float& angle_Z, Image2D_Result* Result_Image
			, Sind_struct_3d& sind_now, int view_number, const Eigen::MatrixXf& Cross_matrix, const int& Num_weight, const DIC_Params& params);


		static void calculation_icgn_sind(Image2D* Ref_Image, Image2D* Cur_Image, Image2D_Result* Result_Image
			, std::vector<Pixel_2D_struct> Sind, Eigen::MatrixXf Cross_matrix, int Num_weight,
			int window_R, int Step, int search_R, float Min_corr, float Min_error, float stop_g = 1e-6, int max_iter = 100,
			Window_Cross_type cross = Window_Cross_type::Circle_type, Interpolation_method interp = Interpolation_method::Quintic_Interpolation);
		static void calculation_icgn_sind2(Image2D* Ref_Image, Image2D* Cur_Image, Image2D_Result* Result_Image
			, std::vector<Pixel_2D_struct> Sind, Eigen::MatrixXf Cross_matrix, int Num_weight,
			int window_R, int Step, int search_R, float Min_corr, float Min_error, float stop_g = 1e-6, int max_iter = 100,
			Window_Cross_type cross = Window_Cross_type::Circle_type, Interpolation_method interp = Interpolation_method::Quintic_Interpolation);

		static void calculation_icgn_pixel(Image2D* Ref_Image, Image2D* Cur_Image, Image2D_Result* Result_Image
			, int point_x, int point_y, const Eigen::MatrixXf& Cross_matrix, const int& Num_weight,
			int window_R, int search_R, float Min_corr, float Min_error
			, Eigen::MatrixXf& New_cur_matrix, Eigen::MatrixXf& Diff_std, Eigen::MatrixXf& Def_du, Eigen::MatrixXf& Def_dv
			, Eigen::MatrixXf& Def_dup1, Eigen::MatrixXf& Def_dup2, Eigen::MatrixXf& Def_dvp1, Eigen::MatrixXf& Def_dvp2
			, Eigen::MatrixXf& norm_diff_matrix, Eigen::MatrixXf& sub_diff_matrix, Eigen::MatrixXf& delta_x_matrix, Eigen::MatrixXf& delta_y_matrix
			, bool use_befor = false, float stop_g = 1e-6, int max_iter = 100,
			Window_Cross_type cross = Window_Cross_type::Circle_type, Interpolation_method interp = Interpolation_method::Quintic_Interpolation);
		static void calculation_icgn_pixel2(Image2D* Ref_Image, Image2D* Cur_Image, Image2D_Result* Result_Image
			, int point_x, int point_y, const Eigen::MatrixXf& Cross_matrix, const int& Num_weight,
			int window_R, int search_R, float Min_corr, float Min_error
			, Eigen::MatrixXf& New_cur_matrix, Eigen::MatrixXf& Diff_std, Eigen::MatrixXf& Def_du, Eigen::MatrixXf& Def_dv
			, Eigen::MatrixXf& Def_dup1, Eigen::MatrixXf& Def_dup2, Eigen::MatrixXf& Def_dup3, Eigen::MatrixXf& Def_dup4, Eigen::MatrixXf& Def_dup5
			, Eigen::MatrixXf& Def_dvp1, Eigen::MatrixXf& Def_dvp2, Eigen::MatrixXf& Def_dvp3, Eigen::MatrixXf& Def_dvp4, Eigen::MatrixXf& Def_dvp5
			, Eigen::MatrixXf& norm_diff_matrix, Eigen::MatrixXf& sub_diff_matrix
			, Eigen::MatrixXf& delta_x_matrix, Eigen::MatrixXf& delta_y_matrix
			, bool use_befor = false, float stop_g = 1e-6, int max_iter = 100,
			Window_Cross_type cross = Window_Cross_type::Circle_type, Interpolation_method interp = Interpolation_method::Quintic_Interpolation);



		static void calculation_icgn_pixel_point(Image2D* Ref_Image, Image2D* Cur_Image, DIC_Result_2D_struct_point* Result_Image
			, int point_x, int point_y, const Eigen::MatrixXf& Cross_matrix, const int& Num_weight,
			int window_R, int search_R, float Min_corr, float Min_error
			, Eigen::MatrixXf& New_cur_matrix, Eigen::MatrixXf& Diff_std, Eigen::MatrixXf& Def_du, Eigen::MatrixXf& Def_dv
			, Eigen::MatrixXf& Def_dup1, Eigen::MatrixXf& Def_dup2, Eigen::MatrixXf& Def_dvp1, Eigen::MatrixXf& Def_dvp2
			, Eigen::MatrixXf& norm_diff_matrix, Eigen::MatrixXf& sub_diff_matrix, Eigen::MatrixXf& delta_x_matrix, Eigen::MatrixXf& delta_y_matrix
			, float stop_g = 1e-6, int max_iter = 100,
			Window_Cross_type cross = Window_Cross_type::Circle_type, Interpolation_method interp = Interpolation_method::Quintic_Interpolation);
		static void calculation_icgn_pixel2_point(Image2D* Ref_Image, Image2D* Cur_Image, DIC_Result_2D_struct_point* Result_Image
			, int point_x, int point_y, const Eigen::MatrixXf& Cross_matrix, const int& Num_weight,
			int window_R, int search_R, float Min_corr, float Min_error
			, Eigen::MatrixXf& New_cur_matrix, Eigen::MatrixXf& Diff_std, Eigen::MatrixXf& Def_du, Eigen::MatrixXf& Def_dv
			, Eigen::MatrixXf& Def_dup1, Eigen::MatrixXf& Def_dup2, Eigen::MatrixXf& Def_dup3, Eigen::MatrixXf& Def_dup4, Eigen::MatrixXf& Def_dup5
			, Eigen::MatrixXf& Def_dvp1, Eigen::MatrixXf& Def_dvp2, Eigen::MatrixXf& Def_dvp3, Eigen::MatrixXf& Def_dvp4, Eigen::MatrixXf& Def_dvp5
			, Eigen::MatrixXf& norm_diff_matrix, Eigen::MatrixXf& sub_diff_matrix
			, Eigen::MatrixXf& delta_x_matrix, Eigen::MatrixXf& delta_y_matrix
			, float stop_g = 1e-6, int max_iter = 100,
			Window_Cross_type cross = Window_Cross_type::Circle_type, Interpolation_method interp = Interpolation_method::Quintic_Interpolation);


		static void calculation_icgn_pixel_guess(Image2D* Ref_Image, Image2D* Cur_Image, DIC_Result_2D_struct* Result_Image, int point_x, int point_y, Eigen::MatrixXf Cross_matrix, int Num_weight,
			int window_R, int search_R, float Min_corr, float Min_error, float stop_g = 1e-6, int max_iter = 100,
			Window_Cross_type cross = Window_Cross_type::Circle_type, Interpolation_method interp = Interpolation_method::Quintic_Interpolation);
		static void calculation_icgn_pixel2_guess(Image2D* Ref_Image, Image2D* Cur_Image, DIC_Result_2D_struct* Result_Image, int point_x, int point_y, Eigen::MatrixXf Cross_matrix, int Num_weight,
			int window_R, int search_R, float Min_corr, float Min_error, float stop_g = 1e-6, int max_iter = 100,
			Window_Cross_type cross = Window_Cross_type::Circle_type, Interpolation_method interp = Interpolation_method::Quintic_Interpolation);

		static void calculation_strain_pixel(Image2D_Result* Result_Image, Strain_method sm, int Strain_r, int Interval, int Interval_N);
		static void calculation_strain_pixel_3d(Image3D_Result* Result_Image, Strain_method sm, int Strain_r, int Interval, int Interval_N);

		static void calculation_guess_pixel(Image2D* Ref_Image, Image2D_Result* Result_Image, Eigen::MatrixXf Cross_matrix, int Num_weight,int window_R, int Interval);

		static std::vector<Point_2D_struct> Gen_Undistort(std::vector<Point_2D_struct>& pixels,
			std::vector<Camera_params>& cameras, int camera_number);

		static Point_2D_struct Gen_distort_pixel(Point_2D_struct pixels,
			Camera_params cameras);
		static Point_2D_struct Gen_Undistort_pixel(Point_2D_struct pixels,
			Camera_params cameras);

		static Point_3D_struct cal_xyz_from_uv_in_Ncam(const std::vector< Point_2D_struct>& pixel_Now, const std::vector<Eigen::MatrixXf>& Proj);
		static Point_3D_struct cal_xyz_from_uv_in_Ncam_SVD(const std::vector<Point_2D_struct>& pixel_Now, const std::vector<Eigen::MatrixXf>& Proj);

	};
}

