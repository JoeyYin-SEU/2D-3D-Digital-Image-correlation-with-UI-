#pragma once
#include "DIC_IMAGE_DOUBLE.h"
#include "blockingconcurrentqueue.h" 
#include "concurrentqueue.h" 
#include <atomic>
//extern "C" bool Calculation_initial_gpu_double(double* Img_ref, double* Img_cur, double* mask_matrix,
//	double* mean_matrix_ref, double* mean_matrix_cur, DIC_Result_2D_struct_double * Img_result, 
//	int imgW, int imgH, int window_R, int search_R, double Min_corr, Window_Cross_type cross);
//extern "C" bool calculation_icgn_gpu_double(double* Img_ref, double* Img_cur, Hess_struct * hess_ref, InterpCoef_struct * bic_ref, InterpCoef_struct * bic_cur,
//	DIC_Result_2D_struct_double * Img_result, int imgW, int imgH, int window_R, int search_R, double Min_corr, double Min_error, Mean_struct * Cur_Image_mean,
//	double stop_g = 1e-6, int max_iter = 100, Window_Cross_type cross = Window_Cross_type::Circle_type, Interpolation_method interp = Interpolation_method::Quintic_Interpolation);

struct Task {
	Pixel_2D_struct_double current;
	Pixel_2D_struct_double parent;  // 新增父像素信息
};

namespace DIC_DOUBLE
{
	class DIC_algorithm_double
	{
	public:
		static void calculation_2D_global(Image2D_double* Ref_Image, Image2D_double* Cur_Image, std::vector<Sind_struct_double>& Sind,
			Image2D_Result_double* Result_Image, DIC_Params params, long long* milliseconds, long long* cos_Time, bool has_calibra = false, Camera_params param = Camera_params());
		static void calculation_3D_global(Image2D_double* Ref_Image, Image2D_double* Cur_Image, std::vector<Image2D_double>& Cur_Image_view,
			std::vector<Camera_params> param, int view_number, std::vector<Sind_struct_double>& Sind,
			Image3D_Result_double* Result_Image, Image2D_Result_double* result_2d_flag
			, DIC_Params params, bool first_frame, long long* milliseconds, long long* cos_Time);
		static void calculation_2D_global_view(Image2D_double* Ref_Image, Image2D_double* Cur_Image, std::vector<Sind_struct_double>& Sind,
			Image2D_Result_double* Result_Image, DIC_Params params, long long* milliseconds, long long* cos_Time);
		static void calculation_3D_global_view(Image2D_double* Ref_Image, Image2D_double* Cur_Image, Camera_params param_L, Camera_params param_R, std::vector<Sind_struct_double>& Sind,
			Image2D_Result_double* Result_Image, DIC_Params params, long long* milliseconds, long long* cos_Time);
		static DIC_Min_Max_params auto_detect_speckle_area(Image2D_double* Image, Image2D_Mask_double* mask, DIC_auto_ROI_type method, DIC_auto_ROI_params params, bool gpu_enable=false);
	private:
		static void calculation_initial_pixel(Image2D_double* Ref_Image, Image2D_double* Cur_Image, Image2D_Result_double* Result_Image
			, int point_x, int point_y
			, int point_x_ini, int point_y_ini, int window_R, int search_R, int search_step
			, double Min_corr);		
		static void calculation_initial_pixel_with_guess(Image2D_double* Ref_Image, Image2D_double* Cur_Image, Image2D_Result_double* Result_Image
				, int point_x, int point_y
				, DIC_Result_2D_struct_double guess_r, Eigen::MatrixXd Cross_matrix, int Num_weight, int window_R, int search_R, int search_step
				, double Min_corr);

		static void calculation_initial_pixel_view(Image2D_double* Ref_Image, Image2D_double* Cur_Image, Eigen::MatrixXd Proj, Image2D_Result_double* Result_Image
			, int point_x, int point_y
			, int point_x_ini, int point_y_ini, int window_R, int search_step
			, double Min_corr);
		static void calculation_initial_pixel_with_guess_view(Image2D_double* Ref_Image, Image2D_double* Cur_Image, Eigen::MatrixXd Proj, Image2D_Result_double* Result_Image
			, int point_x, int point_y, double point_x_view, double point_y_view
			, DIC_Result_2D_struct_double guess_r, Eigen::MatrixXd Cross_matrix, int Num_weight, int window_R, int search_step
			, double Min_corr);

		static void calculation_icgn_sind(Image2D_double* Ref_Image, Image2D_double* Cur_Image, Image2D_Result_double* Result_Image
			, std::vector<Pixel_2D_struct_double> Sind, Eigen::MatrixXd Cross_matrix, int Num_weight,
			int window_R, int Step, int search_R, double Min_corr, double Min_error, double stop_g = 1e-6, int max_iter = 100,
			Window_Cross_type cross = Window_Cross_type::Circle_type, Interpolation_method interp = Interpolation_method::Quintic_Interpolation);
		static void calculation_icgn_sind2(Image2D_double* Ref_Image, Image2D_double* Cur_Image, Image2D_Result_double* Result_Image
			, std::vector<Pixel_2D_struct_double> Sind, Eigen::MatrixXd Cross_matrix, int Num_weight,
			int window_R, int Step, int search_R, double Min_corr, double Min_error, double stop_g = 1e-6, int max_iter = 100,
			Window_Cross_type cross = Window_Cross_type::Circle_type, Interpolation_method interp = Interpolation_method::Quintic_Interpolation);

		static void calculation_icgn_pixel(Image2D_double* Ref_Image, Image2D_double* Cur_Image, Image2D_Result_double* Result_Image, int point_x, int point_y, Eigen::MatrixXd Cross_matrix, int Num_weight,
			int window_R, int search_R, double Min_corr, double Min_error,bool use_befor = false, double stop_g = 1e-6, int max_iter = 100,
			Window_Cross_type cross = Window_Cross_type::Circle_type, Interpolation_method interp = Interpolation_method::Quintic_Interpolation);
		static void calculation_icgn_pixel2(Image2D_double* Ref_Image, Image2D_double* Cur_Image, Image2D_Result_double* Result_Image, int point_x, int point_y, Eigen::MatrixXd Cross_matrix, int Num_weight,
			int window_R, int search_R, double Min_corr, double Min_error, bool use_befor = false, double stop_g = 1e-6, int max_iter = 100,
			Window_Cross_type cross = Window_Cross_type::Circle_type, Interpolation_method interp = Interpolation_method::Quintic_Interpolation);

		static void calculation_strain_pixel(Image2D_Result_double* Result_Image, int Strain_r, int Interval);
		static void calculation_strain_pixel_3d(Image3D_Result_double* Result_Image, int Strain_r, int Interval);

		static std::vector<Point_2D_struct_double> Gen_Undistort_pixel(std::vector<Point_2D_struct_double>& pixels,
			std::vector<Camera_params>& cameras, int camera_number);

		static Point_3D_struct_double cal_xyz_from_uv_in_Ncam(std::vector< Point_2D_struct_double> pixel_Now, std::vector<Eigen::MatrixXd> Proj);

	};
}

