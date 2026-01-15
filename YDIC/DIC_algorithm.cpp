#include "DIC_algorithm.h"
#include <qmath.h>
namespace DIC
{
	void DIC_algorithm::calculation_2D_global(Image2D* Ref_Image, Image2D* Cur_Image, std::vector<Sind_struct>& Sind
		, Image2D_Result* Result_Image, DIC_Params params, bool has_line, long long* milliseconds, long long* cos_Time
		, bool has_calibra, Camera_params param)
	{
		Result_Image->valid_points = 0;

		Result_Image->interval = params.interval;
		Result_Image->interval_N = params.search_Step_N_strain;
		if (!(Ref_Image->GetDICparam() == params)
			|| (params.order == First_order && !(Ref_Image->hess_mat.hess_valid()))
			|| (params.order == Second_order && !(Ref_Image->hess_mat.hess2_valid()))
			|| (params.order == D32_mixed && (!(Ref_Image->hess_mat.hess2_valid()) || !(Ref_Image->hess_mat.hess_valid()))
				|| !Ref_Image->finished_hess || !Ref_Image->finished_inter))
		{
			Ref_Image->SetDICparam(params);
			if (Result_Image->need_stop)
			{
				return;
			}
			Ref_Image->perform_interpcoef_for_ref();
			if (Result_Image->need_stop)
			{
				return;
			}
			Ref_Image->perform_hess();
		}

		
		if (has_calibra)
		{

#pragma omp parallel for 
			for (int ii = 0; ii < Ref_Image->eg_mat.rows(); ii++)
			{
				for (int jj = 0; jj < Ref_Image->eg_mat.cols(); jj++)
				{
					if (Result_Image->need_stop)
					{
						continue;
					}
					if (Result_Image->at_result_before_valid(ii, jj) != false && Result_Image->at_result_befero(ii, jj).valid)
					{
						auto pixel_ref = Gen_Undistort_pixel(Point_2D_struct(jj, ii), param);
						auto pixel_nowcc = Point_2D_struct(pixel_ref.x + Result_Image->at_result_befero(ii, jj).Displace_pixel.y,
							pixel_ref.y + Result_Image->at_result_befero(ii, jj).Displace_pixel.x);
						auto pixel_now = Gen_distort_pixel(pixel_nowcc, param);
						Result_Image->at_result(ii, jj).Cur_pixel = Point_2D_struct(pixel_now.y, pixel_now.x);
						Result_Image->at_result(ii, jj).Displace_pixel = Point_2D_struct(pixel_now.y - ii, pixel_now.x - jj);
					}
				}
			}
		}
		//if (!(Cur_Image->GetDICparam() == params))
		{
			Cur_Image->SetDICparam(params);
			if (Result_Image->need_stop)
			{
				return;
			}

			if (params.pre_cal || params.used_gpu)
			{
				Cur_Image->perform_interpcoef(true);
			}
			else
			{
				Cur_Image->perform_interpcoef(false);
			}

			if (Result_Image->need_stop)
			{
				return;
			}
		}
		if (Ref_Image->need_stop || Cur_Image->need_stop || Result_Image->need_stop)
		{
			return;
		}
		auto Sind_copy = Sind;
		Sind.clear();
		switch (params.order)
		{
		case First_order:
			for (int ii = 0; ii < Sind_copy.size(); ii++)
			{
				if (Sind_copy[ii].pos.x >= 0 && Sind_copy[ii].pos.x < Ref_Image->hess_mat.height
					&& Sind_copy[ii].pos.y >= 0 && Sind_copy[ii].pos.y < Ref_Image->hess_mat.width)
				{
					if (Ref_Image->hess_mat.at_hess_valid(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y)
						&& Ref_Image->hess_mat.at_hess(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
					{
						Sind.push_back(Sind_copy[ii]);
					}
				}
			}
			break;
		case Second_order:
			for (int ii = 0; ii < Sind_copy.size(); ii++)
			{
				if (Sind_copy[ii].pos.x >= 0 && Sind_copy[ii].pos.x < Ref_Image->hess_mat.height
					&& Sind_copy[ii].pos.y >= 0 && Sind_copy[ii].pos.y < Ref_Image->hess_mat.width)
				{
					if (Ref_Image->hess_mat.at_hess2_valid(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y)
						&& Ref_Image->hess_mat.at_hess2(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
					{
						Sind.push_back(Sind_copy[ii]);
					}
				}
			}
			break;
		case D32_mixed:
			for (int ii = 0; ii < Sind_copy.size(); ii++)
			{
				if (Sind_copy[ii].pos.x >= 0 && Sind_copy[ii].pos.x < Ref_Image->hess_mat.height
					&& Sind_copy[ii].pos.y >= 0 && Sind_copy[ii].pos.y < Ref_Image->hess_mat.width)
				{
					if (Ref_Image->hess_mat.at_hess_valid(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y) && Ref_Image->hess_mat.at_hess(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
					{
						Sind.push_back(Sind_copy[ii]);
					}
				}
			}
			break;
		default:
			for (int ii = 0; ii < Sind_copy.size(); ii++)
			{
				if (Sind_copy[ii].pos.x >= 0 && Sind_copy[ii].pos.x < Ref_Image->hess_mat.height
					&& Sind_copy[ii].pos.y >= 0 && Sind_copy[ii].pos.y < Ref_Image->hess_mat.width)
				{
					if (Ref_Image->hess_mat.at_hess_valid(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y) && Ref_Image->hess_mat.at_hess(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
					{
						Sind.push_back(Sind_copy[ii]);
					}
				}
			}
			break;
		}

		float Num_weight = 0;
		int window_R = params.radius;
		int duak_R = window_R * window_R;
		Eigen::MatrixXf Cross_matrix = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		for (int pp = -window_R; pp < window_R + 1; ++pp)
		{
			for (int qq = -window_R; qq < window_R + 1; ++qq)
			{
				if (params.area_type == Window_Cross_type::Circle_type)
				{
					if ((pp * pp + qq * qq) <= duak_R)
					{
						Cross_matrix(pp + window_R, qq + window_R) = 1;
						Num_weight += 1.0;
					}
					else
					{
						Cross_matrix(pp + window_R, qq + window_R) = 0;
					}
				}
				if (params.area_type == Window_Cross_type::Square_type)
				{
					Cross_matrix(pp + window_R, qq + window_R) = 1;
					Num_weight += 1.0;
				}
			}
		}
		tbb::parallel_for(tbb::blocked_range<size_t>(0, Sind.size()), [&](const tbb::blocked_range<size_t>& r) {
			for (size_t ii = r.begin(); ii < r.end(); ++ii) {
				if (Result_Image->need_stop) {
					continue; 
				}

				calculation_sind_pixel(Ref_Image, Cur_Image, Result_Image, Sind[ii], Cross_matrix, Num_weight, params);

				if (Result_Image->at_result_valid(Sind[ii].pos.x, Sind[ii].pos.y) &&
					Result_Image->at_result(Sind[ii].pos.x, Sind[ii].pos.y).valid) {

					auto& result = Result_Image->at_result(Sind[ii].pos.x, Sind[ii].pos.y);
					Sind[ii].pos_view.x = result.Cur_pixel.x;
					Sind[ii].pos_view.y = result.Cur_pixel.y;
					Sind[ii].dic_p = result;
					Sind[ii].valid = true;

					for (int ci = -params.radius; ci <= params.radius; ++ci) {
						for (int cj = -params.radius; cj <= params.radius; ++cj) {
							int x = Sind[ii].pos_view.x + ci;
							int y = Sind[ii].pos_view.y + cj;

							if (x >= 0 && x < Cur_Image->eg_mat.rows() &&
								y >= 0 && y < Cur_Image->eg_mat.cols()) {
								Sind[ii].Update_map(ci + params.radius, cj + params.radius) =
									Cur_Image->eg_mat(x, y);
							}
							else {
								Sind[ii].Update_map(ci + params.radius, cj + params.radius) = 0.0f;
							}
						}
					}
				}
				else {
					Sind[ii].valid = false;
				}
			}
			});
		for (int ii = 0; ii < Sind.size(); ii++)
		{
			if (Sind[ii].valid)
			{
				Result_Image->valid_points++;
			}
		}

		if (Result_Image->need_stop)
		{
			return;
		}
		std::vector<Pixel_2D_struct> pos_link;
		for (int ii = 0; ii < Sind.size(); ii++)
		{
			if (Sind[ii].valid)
			{
				pos_link.push_back(Sind[ii].pos);
			}
		}

		*milliseconds = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
		if (!params.all_points)
		{
			switch (params.order)
			{
			case First_order:
				calculation_icgn_sind(Ref_Image, Cur_Image, Result_Image, pos_link, Cross_matrix, Num_weight, window_R
					, params.interval, params.search_R, params.Min_corr, params.Min_error, params.stop_g
					, params.max_iter, params.area_type, params.interpolation_base);
				break;
			case Second_order:
				calculation_icgn_sind2(Ref_Image, Cur_Image, Result_Image, pos_link, Cross_matrix, Num_weight, window_R
					, params.interval, params.search_R, params.Min_corr, params.Min_error, params.stop_g
					, params.max_iter, params.area_type, params.interpolation_base);
				break;
			case D32_mixed:
				calculation_icgn_sind(Ref_Image, Cur_Image, Result_Image, pos_link, Cross_matrix, Num_weight, window_R
					, params.interval, params.search_R, params.Min_corr, params.Min_error, params.stop_g
					, params.max_iter, params.area_type, params.interpolation_base);
				break;
			default:
				calculation_icgn_sind(Ref_Image, Cur_Image, Result_Image, pos_link, Cross_matrix, Num_weight, window_R
					, params.interval, params.search_R, params.Min_corr, params.Min_error, params.stop_g
					, params.max_iter, params.area_type, params.interpolation_base);
				break;
			}
		}

		cv::Mat resultMat = cv::Mat::zeros(Ref_Image->eg_mat.rows(), Ref_Image->eg_mat.cols(), CV_8UC3);

		for (int ii = 0; ii < Ref_Image->eg_mat.rows(); ii++)
		{
			for (int jj = 0; jj < Ref_Image->eg_mat.cols(); jj++)
			{
				if (Result_Image->need_stop)
				{
					continue;
				}
				if (Result_Image->at_result_valid(ii, jj) && Result_Image->at_result(ii, jj).valid)
				{
					resultMat.at<cv::Vec3b>(ii, jj) = cv::Vec3b(255, 255, 255);
				}
			}
		}
		if (has_line)
		{
			switch (params.order)
			{
			case First_order:
				calculation_icgn_sind(Ref_Image, Cur_Image, Result_Image, pos_link, Cross_matrix, Num_weight, window_R
					, 1, params.search_R, params.Min_corr, params.Min_error, params.stop_g
					, params.max_iter, params.area_type, params.interpolation_base);
				break;
			case Second_order:
				calculation_icgn_sind2(Ref_Image, Cur_Image, Result_Image, pos_link, Cross_matrix, Num_weight, window_R
					, 1, params.search_R, params.Min_corr, params.Min_error, params.stop_g
					, params.max_iter, params.area_type, params.interpolation_base);
				break;
			case D32_mixed:
				calculation_icgn_sind(Ref_Image, Cur_Image, Result_Image, pos_link, Cross_matrix, Num_weight, window_R
					, 1, params.search_R, params.Min_corr, params.Min_error, params.stop_g
					, params.max_iter, params.area_type, params.interpolation_base);
				break;
			default:
				calculation_icgn_sind(Ref_Image, Cur_Image, Result_Image, pos_link, Cross_matrix, Num_weight, window_R
					, 1, params.search_R, params.Min_corr, params.Min_error, params.stop_g
					, params.max_iter, params.area_type, params.interpolation_base);
				break;
			}
		}
		for (int ii = 0; ii < Ref_Image->eg_mat.rows(); ii++)
		{
			for (int jj = 0; jj < Ref_Image->eg_mat.cols(); jj++)
			{
				if (Result_Image->need_stop)
				{
					continue;
				}
				if (Result_Image->at_result_valid(ii, jj) && Result_Image->at_result(ii, jj).valid)
				{
					resultMat.at<cv::Vec3b>(ii, jj) = cv::Vec3b(255, 255, 255);
				}
			}
		}
		*cos_Time = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - *milliseconds;
		*milliseconds = 0;
		if (params.guess && !Result_Image->need_stop)
		{
			calculation_guess_pixel(Ref_Image, Result_Image, Cross_matrix, Num_weight, window_R, params.interval);
		}
		if (!Result_Image->need_stop)
		{
			if (has_calibra)
			{

#pragma omp parallel for
				for (int ii = 0; ii < Ref_Image->eg_mat.rows(); ii++)
				{
					for (int jj = 0; jj < Ref_Image->eg_mat.cols(); jj++)
					{
						if (Result_Image->need_stop)
						{
							continue;;
						}
						if (Result_Image->at_result_valid(ii, jj) != false && Result_Image->at_result(ii, jj).valid)
						{
							Point_2D_struct pixel_nowc = Point_2D_struct(Result_Image->at_result(ii, jj).Cur_pixel.y, Result_Image->at_result(ii, jj).Cur_pixel.x);
							auto pixel_ref = Gen_Undistort_pixel(Point_2D_struct(jj, ii), param);
							auto pixel_now = Gen_Undistort_pixel(pixel_nowc, param);
							Result_Image->at_result(ii, jj).Cur_pixel = Point_2D_struct(pixel_now.y, pixel_now.x);
							auto k = Point_2D_struct(pixel_now.y - pixel_ref.y, pixel_now.x - pixel_ref.x);
							Result_Image->at_result(ii, jj).Displace_pixel = Point_2D_struct(pixel_now.y - pixel_ref.y, pixel_now.x - pixel_ref.x);
						}
					}
				}
			}
			if (!params.D3_flag && params.cal_e)
			{
				calculation_strain_pixel(Result_Image, params.strain_method, params.cal_e_r, params.interval, params.search_Step_N_strain);
			}
		}
		
	}
	void DIC_algorithm::calculation_2D_global_point(Image2D* Ref_Image, Image2D* Cur_Image, std::vector<Sind_struct>& Sind
		, std::vector<DIC_Result_2D_struct_point>* Result_Image, DIC_Params params, long long* milliseconds, long long* cos_Time
		, bool has_calibra, Camera_params param)
	{
		if (!(Ref_Image->GetDICparam() == params)
			|| (params.order == First_order && !(Ref_Image->hess_mat.hess_valid()))
			|| (params.order == Second_order && !(Ref_Image->hess_mat.hess2_valid()))
			|| (params.order == D32_mixed && (!(Ref_Image->hess_mat.hess2_valid()) || !(Ref_Image->hess_mat.hess_valid()))
				|| !Ref_Image->finished_hess || !Ref_Image->finished_inter))
		{
			Ref_Image->SetDICparam(params);
			Ref_Image->perform_interpcoef_for_ref();
			Ref_Image->perform_hess();
		}


		if (has_calibra)
		{

#pragma omp parallel for //collapse(2)
			for (int ii = 0; ii < Result_Image->size(); ii++)
			{
				auto pixel_ref = Gen_Undistort_pixel(Point_2D_struct(Result_Image->at(ii).Index_pixel.y, Result_Image->at(ii).Index_pixel.x), param);
				auto pixel_nowcc = Point_2D_struct(pixel_ref.x + Result_Image->at(ii).Displace_pixel.y,
					pixel_ref.y + Result_Image->at(ii).Displace_pixel.x);
				auto pixel_now = Gen_distort_pixel(pixel_nowcc, param);
				Result_Image->at(ii).Cur_pixel = Point_2D_struct(pixel_now.y, pixel_now.x);
				Result_Image->at(ii).Displace_pixel = Point_2D_struct(pixel_now.y - Result_Image->at(ii).Index_pixel.x, pixel_now.x - Result_Image->at(ii).Index_pixel.y);
			}
		}
		Cur_Image->SetDICparam(params);
		if (params.pre_cal || params.used_gpu)
		{
			Cur_Image->perform_interpcoef(true);
		}
		else
		{
			Cur_Image->perform_interpcoef(false);
		}
		auto Sind_copy = Sind;
		Sind.clear();
		switch (params.order)
		{
		case First_order:
			for (int ii = 0; ii < Sind_copy.size(); ii++)
			{
				if (Sind_copy[ii].pos.x >= 0 && Sind_copy[ii].pos.x < Ref_Image->hess_mat.height
					&& Sind_copy[ii].pos.y >= 0 && Sind_copy[ii].pos.y < Ref_Image->hess_mat.width)
				{
					if (Ref_Image->hess_mat.at_hess_valid(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y)
						&& Ref_Image->hess_mat.at_hess(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
					{
						Sind.push_back(Sind_copy[ii]);
					}
				}
			}
			break;
		case Second_order:
			for (int ii = 0; ii < Sind_copy.size(); ii++)
			{
				if (Sind_copy[ii].pos.x >= 0 && Sind_copy[ii].pos.x < Ref_Image->hess_mat.height
					&& Sind_copy[ii].pos.y >= 0 && Sind_copy[ii].pos.y < Ref_Image->hess_mat.width)
				{
					if (Ref_Image->hess_mat.at_hess2_valid(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y)
						&& Ref_Image->hess_mat.at_hess2(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
					{
						Sind.push_back(Sind_copy[ii]);
					}
				}
			}
			break;
		case D32_mixed:
			for (int ii = 0; ii < Sind_copy.size(); ii++)
			{
				if (Sind_copy[ii].pos.x >= 0 && Sind_copy[ii].pos.x < Ref_Image->hess_mat.height
					&& Sind_copy[ii].pos.y >= 0 && Sind_copy[ii].pos.y < Ref_Image->hess_mat.width)
				{
					if (Ref_Image->hess_mat.at_hess_valid(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y) && Ref_Image->hess_mat.at_hess(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
					{
						Sind.push_back(Sind_copy[ii]);
					}
				}
			}
			break;
		default:
			for (int ii = 0; ii < Sind_copy.size(); ii++)
			{
				if (Sind_copy[ii].pos.x >= 0 && Sind_copy[ii].pos.x < Ref_Image->hess_mat.height
					&& Sind_copy[ii].pos.y >= 0 && Sind_copy[ii].pos.y < Ref_Image->hess_mat.width)
				{
					if (Ref_Image->hess_mat.at_hess_valid(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y) && Ref_Image->hess_mat.at_hess(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
					{
						Sind.push_back(Sind_copy[ii]);
					}
				}
			}
			break;
		}

		float Num_weight = 0;
		int window_R = params.radius;
		int duak_R = window_R * window_R;
		Eigen::MatrixXf Cross_matrix = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		for (int pp = -window_R; pp < window_R + 1; ++pp)
		{
			for (int qq = -window_R; qq < window_R + 1; ++qq)
			{
				if (params.area_type == Window_Cross_type::Circle_type)
				{
					if ((pp * pp + qq * qq) <= duak_R)
					{
						Cross_matrix(pp + window_R, qq + window_R) = 1;
						Num_weight += 1.0;
					}
					else
					{
						Cross_matrix(pp + window_R, qq + window_R) = 0;
					}
				}
				if (params.area_type == Window_Cross_type::Square_type)
				{
					Cross_matrix(pp + window_R, qq + window_R) = 1;
					Num_weight += 1.0;
				}
			}
		}
		*milliseconds = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
		tbb::parallel_for(tbb::blocked_range<size_t>(0, Sind.size()),
			[&](const tbb::blocked_range<size_t>& r)
			{
				for (size_t ii = r.begin(); ii < r.end(); ++ii)
				{
					calculation_sind_pixel_point(Ref_Image, Cur_Image, &(Result_Image->at(ii)), Sind[ii], Cross_matrix, Num_weight, params);

					if (Result_Image->at(ii).valid)
					{
						Sind[ii].pos_view.x = Result_Image->at(ii).Cur_pixel.x;
						Sind[ii].pos_view.y = Result_Image->at(ii).Cur_pixel.y;
						Sind[ii].dic_p.Cur_pixel = Result_Image->at(ii).Cur_pixel;
						Sind[ii].dic_p.Displace_pixel = Result_Image->at(ii).Displace_pixel;
						Sind[ii].dic_p.dudp1 = Result_Image->at(ii).dudp1;
						Sind[ii].dic_p.dvdp1 = Result_Image->at(ii).dvdp1;
						Sind[ii].dic_p.dudp2 = Result_Image->at(ii).dudp2;
						Sind[ii].dic_p.dvdp2 = Result_Image->at(ii).dvdp2;
						Sind[ii].dic_p.dudp3 = Result_Image->at(ii).dudp3;
						Sind[ii].dic_p.dvdp3 = Result_Image->at(ii).dvdp3;
						Sind[ii].dic_p.dudp4 = Result_Image->at(ii).dudp4;
						Sind[ii].dic_p.dvdp4 = Result_Image->at(ii).dvdp4;
						Sind[ii].dic_p.dudp5 = Result_Image->at(ii).dudp5;
						Sind[ii].dic_p.dvdp5 = Result_Image->at(ii).dvdp5;
						Sind[ii].dic_p.NCC = Result_Image->at(ii).NCC;
						Sind[ii].valid = true;

						if (has_calibra)
						{
							Point_2D_struct pixel_nowc = Point_2D_struct(Result_Image->at(ii).Cur_pixel.y, Result_Image->at(ii).Cur_pixel.x);
							auto pixel_ref = Gen_Undistort_pixel(Point_2D_struct(Result_Image->at(ii).Index_pixel.y, Result_Image->at(ii).Index_pixel.x), param);
							auto pixel_now = Gen_Undistort_pixel(pixel_nowc, param);
							Result_Image->at(ii).Cur_pixel = Point_2D_struct(pixel_now.y, pixel_now.x);
							auto k = Point_2D_struct(pixel_now.y - pixel_ref.y, pixel_now.x - pixel_ref.x);
							Result_Image->at(ii).Displace_pixel = Point_2D_struct(pixel_now.y - pixel_ref.y, pixel_now.x - pixel_ref.x);
						}
						for (int ci = -params.radius; ci <= params.radius; ci++)
						{
							for (int cj = -params.radius; cj <= params.radius; cj++)
							{
								int x = Sind[ii].pos_view.x + ci;
								int y = Sind[ii].pos_view.y + cj;
								if (x >= 0 && x < Cur_Image->eg_mat.rows() &&
									y >= 0 && y < Cur_Image->eg_mat.cols())
								{
									Sind[ii].Update_map(ci + params.radius, cj + params.radius) =
										Cur_Image->eg_mat(x, y);
								}
								else
								{
									Sind[ii].Update_map(ci + params.radius, cj + params.radius) = 0.0f;
								}
							}
						}
					}
					else
					{
						Sind[ii].valid = false;
					}
				}
			});

		*cos_Time = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - *milliseconds;

		*milliseconds = 0;
	}
	void DIC_algorithm::calculation_2D_global_point_vector(Image2D* Ref_Image, std::vector<Image2D*> Cur_Image, std::vector<Sind_struct>& Sind,
		std::vector<DIC_Result_2D_struct_point>* Result_Image, std::vector<std::vector<DIC_Result_2D_struct_point>>& Result_Image_vector,
		DIC_Params params, long long* milliseconds
		, long long* cos_Time, bool has_calibra, Camera_params param)
	{
		if (!(Ref_Image->GetDICparam() == params)
			|| (params.order == First_order && !(Ref_Image->hess_mat.hess_valid()))
			|| (params.order == Second_order && !(Ref_Image->hess_mat.hess2_valid()))
			|| (params.order == D32_mixed && (!(Ref_Image->hess_mat.hess2_valid()) || !(Ref_Image->hess_mat.hess_valid())))
			|| !Ref_Image->finished_hess || !Ref_Image->finished_inter)
		{
			Ref_Image->SetDICparam(params);
			Ref_Image->perform_interpcoef_for_ref();
			Ref_Image->perform_hess();
		}


		if (has_calibra)
		{
			for (int ii = 0; ii < Result_Image->size(); ii++)
			{
				auto pixel_ref = Gen_Undistort_pixel(Point_2D_struct(Result_Image->at(ii).Index_pixel.y, Result_Image->at(ii).Index_pixel.x), param);
				auto pixel_nowcc = Point_2D_struct(pixel_ref.x + Result_Image->at(ii).Displace_pixel.y,
					pixel_ref.y + Result_Image->at(ii).Displace_pixel.x);
				auto pixel_now = Gen_distort_pixel(pixel_nowcc, param);
				Result_Image->at(ii).Cur_pixel = Point_2D_struct(pixel_now.y, pixel_now.x);
				Result_Image->at(ii).Displace_pixel = Point_2D_struct(pixel_now.y - Result_Image->at(ii).Index_pixel.x, pixel_now.x - Result_Image->at(ii).Index_pixel.y);
			}
		}
		for (int ii = 0; ii < Cur_Image.size(); ii++)
		{
			Cur_Image[ii]->SetDICparam(params);
			if (params.pre_cal || params.used_gpu)
			{
				Cur_Image[ii]->perform_interpcoef(true);
			}
			else
			{
				Cur_Image[ii]->perform_interpcoef(false);
			}
		}
		auto Sind_copy = Sind;
		Sind.clear();
		switch (params.order)
		{
		case First_order:
			for (int ii = 0; ii < Sind_copy.size(); ii++)
			{
				if (Sind_copy[ii].pos.x >= 0 && Sind_copy[ii].pos.x < Ref_Image->hess_mat.height
					&& Sind_copy[ii].pos.y >= 0 && Sind_copy[ii].pos.y < Ref_Image->hess_mat.width)
				{
					if (Ref_Image->hess_mat.at_hess_valid(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y)
						&& Ref_Image->hess_mat.at_hess(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
					{
						Sind.push_back(Sind_copy[ii]);
					}
				}
			}
			break;
		case Second_order:
			for (int ii = 0; ii < Sind_copy.size(); ii++)
			{
				if (Sind_copy[ii].pos.x >= 0 && Sind_copy[ii].pos.x < Ref_Image->hess_mat.height
					&& Sind_copy[ii].pos.y >= 0 && Sind_copy[ii].pos.y < Ref_Image->hess_mat.width)
				{
					if (Ref_Image->hess_mat.at_hess2_valid(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y)
						&& Ref_Image->hess_mat.at_hess2(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
					{
						Sind.push_back(Sind_copy[ii]);
					}
				}
			}
			break;
		case D32_mixed:
			for (int ii = 0; ii < Sind_copy.size(); ii++)
			{
				if (Sind_copy[ii].pos.x >= 0 && Sind_copy[ii].pos.x < Ref_Image->hess_mat.height
					&& Sind_copy[ii].pos.y >= 0 && Sind_copy[ii].pos.y < Ref_Image->hess_mat.width)
				{
					if (Ref_Image->hess_mat.at_hess_valid(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y) && Ref_Image->hess_mat.at_hess(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
					{
						Sind.push_back(Sind_copy[ii]);
					}
				}
			}
			break;
		default:
			for (int ii = 0; ii < Sind_copy.size(); ii++)
			{
				if (Sind_copy[ii].pos.x >= 0 && Sind_copy[ii].pos.x < Ref_Image->hess_mat.height
					&& Sind_copy[ii].pos.y >= 0 && Sind_copy[ii].pos.y < Ref_Image->hess_mat.width)
				{
					if (Ref_Image->hess_mat.at_hess_valid(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y) && Ref_Image->hess_mat.at_hess(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
					{
						Sind.push_back(Sind_copy[ii]);
					}
				}
			}
			break;
		}

		float Num_weight = 0;
		int window_R = params.radius;
		int duak_R = window_R * window_R;
		Eigen::MatrixXf Cross_matrix = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		for (int pp = -window_R; pp < window_R + 1; ++pp)
		{
			for (int qq = -window_R; qq < window_R + 1; ++qq)
			{
				if (params.area_type == Window_Cross_type::Circle_type)
				{
					if ((pp * pp + qq * qq) <= duak_R)
					{
						Cross_matrix(pp + window_R, qq + window_R) = 1;
						Num_weight += 1.0;
					}
					else
					{
						Cross_matrix(pp + window_R, qq + window_R) = 0;
					}
				}
				if (params.area_type == Window_Cross_type::Square_type)
				{
					Cross_matrix(pp + window_R, qq + window_R) = 1;
					Num_weight += 1.0;
				}
			}
		}
		*milliseconds = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
		Result_Image_vector.clear();
		Result_Image_vector.resize(Cur_Image.size());

		for (int psc = 0; psc < Cur_Image.size(); psc++)
		{
			Result_Image_vector[psc].resize(Sind.size());
		}
		tbb::parallel_for(tbb::blocked_range<size_t>(0, Sind.size()),
			[&](const tbb::blocked_range<size_t>& r)
			{
				for (size_t ii = r.begin(); ii < r.end(); ++ii)
				{
					for (int psc = 0; psc < Cur_Image.size(); psc++)
					{
						calculation_sind_pixel_point(Ref_Image, Cur_Image[psc], &(Result_Image->at(ii)), Sind[ii], Cross_matrix, Num_weight, params);

						if (Result_Image->at(ii).valid)
						{
							Sind[ii].pos_view.x = Result_Image->at(ii).Cur_pixel.x;
							Sind[ii].pos_view.y = Result_Image->at(ii).Cur_pixel.y;
							Sind[ii].dic_p.Cur_pixel = Result_Image->at(ii).Cur_pixel;
							Sind[ii].dic_p.Displace_pixel = Result_Image->at(ii).Displace_pixel;
							Sind[ii].dic_p.dudp1 = Result_Image->at(ii).dudp1;
							Sind[ii].dic_p.dvdp1 = Result_Image->at(ii).dvdp1;
							Sind[ii].dic_p.dudp2 = Result_Image->at(ii).dudp2;
							Sind[ii].dic_p.dvdp2 = Result_Image->at(ii).dvdp2;
							Sind[ii].dic_p.dudp3 = Result_Image->at(ii).dudp3;
							Sind[ii].dic_p.dvdp3 = Result_Image->at(ii).dvdp3;
							Sind[ii].dic_p.dudp4 = Result_Image->at(ii).dudp4;
							Sind[ii].dic_p.dvdp4 = Result_Image->at(ii).dvdp4;
							Sind[ii].dic_p.dudp5 = Result_Image->at(ii).dudp5;
							Sind[ii].dic_p.dvdp5 = Result_Image->at(ii).dvdp5;
							Sind[ii].dic_p.NCC = Result_Image->at(ii).NCC;
							Sind[ii].valid = true;

							for (int ci = -params.radius; ci <= params.radius; ci++)
							{
								for (int cj = -params.radius; cj <= params.radius; cj++)
								{
									int x = Sind[ii].pos_view.x + ci;
									int y = Sind[ii].pos_view.y + cj;
									if (x >= 0 && x < Cur_Image[psc]->eg_mat.rows() &&
										y >= 0 && y < Cur_Image[psc]->eg_mat.cols())
									{
										Sind[ii].Update_map(ci + params.radius, cj + params.radius) =
											Cur_Image[psc]->eg_mat(x, y);
									}
									else
									{
										Sind[ii].Update_map(ci + params.radius, cj + params.radius) = 0.0f;
									}
								}
							}
							if (has_calibra)
							{
								Point_2D_struct pixel_nowc = Point_2D_struct(Result_Image->at(ii).Cur_pixel.y, Result_Image->at(ii).Cur_pixel.x);
								auto pixel_ref = Gen_Undistort_pixel(Point_2D_struct(Result_Image->at(ii).Index_pixel.y, Result_Image->at(ii).Index_pixel.x), param);
								auto pixel_now = Gen_Undistort_pixel(pixel_nowc, param);
								Result_Image->at(ii).Cur_pixel = Point_2D_struct(pixel_now.y, pixel_now.x);
								auto k = Point_2D_struct(pixel_now.y - pixel_ref.y, pixel_now.x - pixel_ref.x);
								Result_Image->at(ii).Displace_pixel = Point_2D_struct(pixel_now.y - pixel_ref.y, pixel_now.x - pixel_ref.x);
							}
						}
						else
						{
							Sind[ii].valid = false;
						}
						Result_Image_vector[psc][ii] = Result_Image->at(ii);
					}
				}
			});

		*cos_Time = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - *milliseconds;
		*milliseconds = 0;
	}
	void DIC_algorithm::calculation_3D_global(Image2D* Ref_Image, std::vector<Image2D*> Cur_Image_view,
		std::vector<Camera_params> param, int view_number, std::vector<Sind_struct_3d>& Sind,
		Image3D_Result* Result_Image, DIC::Image2D_Result* result_2d_flag, DIC_Params params, bool first_frame, long long* milliseconds, long long* cos_Time)
	{

		Result_Image->interval = params.interval;
		result_2d_flag->interval = params.interval;
		Result_Image->interval_N = params.search_Step_N_strain;
		result_2d_flag->interval_N = params.search_Step_N_strain;
		std::vector<Eigen::MatrixXf> Proj(view_number); 
		const int mm_rows = Ref_Image->eg_mat.rows();
		const int mm_cols = Ref_Image->eg_mat.cols();


		if (!(Ref_Image->GetDICparam() == params)
			|| (params.order == First_order && !(Ref_Image->hess_mat.hess_valid()))
			|| (params.order == Second_order && !(Ref_Image->hess_mat.hess2_valid()))
			|| (params.order == D32_mixed && (!(Ref_Image->hess_mat.hess2_valid()) || !(Ref_Image->hess_mat.hess_valid())))
			|| !Ref_Image->finished_hess || !Ref_Image->finished_inter)
		{
			Ref_Image->SetDICparam(params);
			if (Result_Image->need_stop)
			{
				return;
			}
			Ref_Image->perform_interpcoef_for_ref();
			if (Result_Image->need_stop)
			{
				return;
			}
			Ref_Image->perform_hess();
		}

		for (int ps = 0; ps < view_number; ps++)
		{
			Proj[ps] = param[ps].Get_P_matrix();
		}
		long long cos_Time_all = 0;
		if (first_frame)
		{
			for (int ps = 1; ps < view_number; ps++)
			{
				if (result_2d_flag->need_stop || Result_Image->need_stop)
				{
					return;
				}
				calculation_3D_global_view(Ref_Image, Cur_Image_view[ps], true, param[0], param[ps], Sind, ps,
					result_2d_flag, params, milliseconds, cos_Time);
				cos_Time_all += *cos_Time;
				if (result_2d_flag->need_stop || Result_Image->need_stop)
				{
					return;
				}

				tbb::parallel_for(
					tbb::blocked_range2d<int>(0, mm_rows,
						0, mm_cols),
					[&](const tbb::blocked_range2d<int>& r) {
						for (int ii = r.rows().begin(); ii < r.rows().end(); ++ii)
						{
							for (int jj = r.cols().begin(); jj < r.cols().end(); ++jj)
							{
								if (result_2d_flag->at_result_valid(ii, jj) &&
									result_2d_flag->at_result(ii, jj).valid)
								{
									if (!Result_Image->at_result(ii, jj).View[0].valid)
									{
										Result_Image->at_result(ii, jj).View[0].Cur_pixel.x = ii;
										Result_Image->at_result(ii, jj).View[0].Cur_pixel.y = jj;
										Result_Image->at_result(ii, jj).View[0].valid = true;
									}
									Result_Image->at_result(ii, jj).View[ps] =
										result_2d_flag->at_result(ii, jj);
								}
							}
						}
					}
				);
				if (result_2d_flag->need_stop || Result_Image->need_stop)
				{
					continue;
				}
			}
			tbb::parallel_for(
				tbb::blocked_range2d<int>(0, mm_rows,
					0, mm_cols),
				[&](const tbb::blocked_range2d<int>& r) {
					for (int ii = r.rows().begin(); ii < r.rows().end(); ++ii)
					{
						for (int jj = r.cols().begin(); jj < r.cols().end(); ++jj)
						{
							if (Result_Image->at_result_valid(ii, jj))
							{
								Result_Image->at_result(ii, jj).valid = false;
							}
						}
					}
				}
			);
			for (int ii = 0; ii < Sind.size(); ii++)
			{
				bool all_pass = true;
				for (int ps = 1; ps < view_number; ps++)
				{
					if (!Sind[ii].valid[ps])
					{
						all_pass = false;
						break;
					}
				}
				if (all_pass)
				{
					Sind[ii].valid_all = true;
				}
			}
			auto triangulate = [&](const std::vector<Point_2D_struct>& pixel_Now, const std::vector<Eigen::MatrixXf>& Proj) {
				if (params.D3_method == D3_re_method::HomSVD) {
					return cal_xyz_from_uv_in_Ncam_SVD(pixel_Now, Proj);
				}
				else {
					return cal_xyz_from_uv_in_Ncam(pixel_Now, Proj);
				}
				};
			tbb::parallel_for(
				tbb::blocked_range2d<int>(0, mm_rows,
					0, mm_cols),
				[&](const tbb::blocked_range2d<int>& r) {
					for (int ii = r.rows().begin(); ii < r.rows().end(); ++ii)
					{
						for (int jj = r.cols().begin(); jj < r.cols().end(); ++jj)
						{
							bool all_pass = true;
							std::vector<Point_2D_struct> pixel_now(view_number);
							for (int ps = 1; ps < view_number; ps++)
							{
								if (Result_Image->at_result_valid(ii, jj) &&
									Result_Image->at_result(ii, jj).View[ps].valid)
								{
									pixel_now[ps].x = Result_Image->at_result(ii, jj).View[ps].Cur_pixel.y;
									pixel_now[ps].y = Result_Image->at_result(ii, jj).View[ps].Cur_pixel.x;
								}
								else
								{
									all_pass = false;
									break;
								}
							}

							if (all_pass)
							{
								Result_Image->at_result(ii, jj).View[0].valid = true;
								Result_Image->at_result(ii, jj).View[0].Cur_pixel.x = ii;
								Result_Image->at_result(ii, jj).View[0].Cur_pixel.y = jj;
								Result_Image->at_result(ii, jj).View[0].Displace_pixel.x = 0;
								Result_Image->at_result(ii, jj).View[0].Displace_pixel.y = 0;
								Result_Image->at_result(ii, jj).View[0].dudp1 = 0;
								Result_Image->at_result(ii, jj).View[0].dudp2 = 0;
								Result_Image->at_result(ii, jj).View[0].dudp3 = 0;
								Result_Image->at_result(ii, jj).View[0].dudp4 = 0;
								Result_Image->at_result(ii, jj).View[0].dudp5 = 0;
								Result_Image->at_result(ii, jj).View[0].dvdp1 = 0;
								Result_Image->at_result(ii, jj).View[0].dvdp2 = 0;
								Result_Image->at_result(ii, jj).View[0].dvdp3 = 0;
								Result_Image->at_result(ii, jj).View[0].dvdp4 = 0;
								Result_Image->at_result(ii, jj).View[0].dvdp5 = 0;
								pixel_now[0].x = jj;
								pixel_now[0].y = ii;
								auto undispixel = Gen_Undistort(pixel_now, param, view_number);
								auto p3 = triangulate(undispixel, Proj);
								Result_Image->at_result(ii, jj).Cur_xyz = p3;
								Result_Image->at_result(ii, jj).Displace_xyz.x = 0;
								Result_Image->at_result(ii, jj).Displace_xyz.y = 0;
								Result_Image->at_result(ii, jj).Displace_xyz.z = 0;
								Result_Image->at_result(ii, jj).valid = true;
								Result_Image->at_result(ii, jj).valid_d = 0;
								Result_Image->at_result(ii, jj).NCC_2d = 1;
								Result_Image->at_result(ii, jj).Iter_2d = 1;
								float ncc_3d = 1;
								int iter_3d = 0;
								for (int ps = 1; ps < view_number; ps++)
								{
									ncc_3d = std::min(ncc_3d, Result_Image->at_result(ii, jj).View[ps].NCC);
									iter_3d = std::max(iter_3d, Result_Image->at_result(ii, jj).View[ps].iter);
								}
								Result_Image->at_result(ii, jj).NCC_3d = ncc_3d;
								Result_Image->at_result(ii, jj).Iter_3d = iter_3d;
							}
						}
					}
				}
			);
			tbb::parallel_for(
				tbb::blocked_range2d<int>(0, mm_rows,
					0, mm_cols),
				[&](const tbb::blocked_range2d<int>& r) {
					for (int ii = r.rows().begin(); ii < r.rows().end(); ++ii)
					{
						for (int jj = r.cols().begin(); jj < r.cols().end(); ++jj)
						{
							if (Result_Image->at_result_valid(ii, jj) &&
								Result_Image->at_result(ii, jj).valid)
							{
								Result_Image->at_result_befero(ii, jj).Cur_xyz =
									Result_Image->at_result(ii, jj).Cur_xyz;
								Result_Image->at_result_befero(ii, jj).valid_d = true;
								Result_Image->at_result_befero(ii, jj).valid = true;

								Result_Image->at_result(ii, jj).NCC_3d =
									Result_Image->at_result(ii, jj).NCC_3d;
								Result_Image->at_result(ii, jj).Iter_3d =
									Result_Image->at_result(ii, jj).Iter_3d;
							}
						}
					}
				}
			);
		}
		else
		{
			tbb::parallel_for(
				tbb::blocked_range2d<int>(0, mm_rows,
					0, mm_cols),
				[&](const tbb::blocked_range2d<int>& r) {
					for (int ii = r.rows().begin(); ii < r.rows().end(); ++ii)
					{
						for (int jj = r.cols().begin(); jj < r.cols().end(); ++jj)
						{
							if (Result_Image->at_result_before_valid(ii, jj) &&
								Result_Image->at_result_befero(ii, jj).bef[0].valid)
							{
								result_2d_flag->at_result_befero(ii, jj) =
									Result_Image->at_result_befero(ii, jj).bef[0];
							}
						}
					}
				}
			);
			calculation_2D_global_view(Ref_Image, Cur_Image_view[0], Sind
				, result_2d_flag, params, milliseconds, cos_Time);
			cos_Time_all += *cos_Time;
			if (result_2d_flag->need_stop || Result_Image->need_stop)
			{
				return;
			}
			tbb::parallel_for(
				tbb::blocked_range2d<int>(0, mm_rows,
					0, mm_cols),
				[&](const tbb::blocked_range2d<int>& range) {
					for (int ii = range.rows().begin(); ii < range.rows().end(); ++ii)
					{
						for (int jj = range.cols().begin(); jj < range.cols().end(); ++jj)
						{
							if (result_2d_flag->at_result_valid(ii, jj) &&
								result_2d_flag->at_result(ii, jj).valid)
							{
								Result_Image->at_result(ii, jj).View[0] =
									result_2d_flag->at_result(ii, jj);
							}
						}
					}
				}
			);
			for (int ps = 1; ps < view_number; ps++)
			{
				if (result_2d_flag->need_stop || Result_Image->need_stop)
				{
					return;
				}
				tbb::parallel_for(
					tbb::blocked_range2d<int>(0, mm_rows, /*row_grain*/64,
						0, mm_cols, /*col_grain*/64),
					[&](const tbb::blocked_range2d<int>& br) noexcept {
						for (int ii = br.rows().begin(); ii != br.rows().end(); ++ii) {
							for (int jj = br.cols().begin(); jj != br.cols().end(); ++jj) {
								if (Result_Image->at_result_before_valid(ii, jj)) {
									auto& befres = Result_Image->at_result_befero(ii, jj);
									if (befres.bef[ps].valid) {
										result_2d_flag->at_result_befero(ii, jj) = befres.bef[ps];
									}
									else {
										result_2d_flag->at_result_befero(ii, jj).valid = false;
									}
								}
								if (result_2d_flag->at_result_valid(ii, jj)) {
									result_2d_flag->at_result(ii, jj).valid = false;
								}
							}
						}
					},
					tbb::static_partitioner{}
				);
				calculation_3D_global_view(Ref_Image, Cur_Image_view[ps], false, param[0], param[ps], Sind, ps,
					result_2d_flag, params, milliseconds, cos_Time);
				cos_Time_all += *cos_Time;
				if (result_2d_flag->need_stop || Result_Image->need_stop)
				{
					return;
				}
				tbb::parallel_for(
					tbb::blocked_range2d<int>(0, mm_rows,
						0, mm_cols),
					[&](const tbb::blocked_range2d<int>& range) {
						for (int ii = range.rows().begin(); ii < range.rows().end(); ++ii)
						{
							for (int jj = range.cols().begin(); jj < range.cols().end(); ++jj)
							{
								if (result_2d_flag->at_result_valid(ii, jj) &&
									result_2d_flag->at_result(ii, jj).valid)
								{
									Result_Image->at_result(ii, jj).View[ps] =
										result_2d_flag->at_result(ii, jj);
								}
							}
						}
					}
				);
			}
			if (!Result_Image->need_stop)
			{
				tbb::parallel_for(
					tbb::blocked_range<int>(0, mm_rows),
					[&](const tbb::blocked_range<int>& range) {
						for (int ii = range.begin(); ii < range.end(); ++ii)
						{
							for (int jj = 0; jj < mm_cols; ++jj)
							{
								if (Result_Image->at_result_valid(ii, jj))
								{
									Result_Image->at_result(ii, jj).valid = false;
								}
							}
						}
					}
				);
				for (int ii = 0; ii < Sind.size(); ii++)
				{
					bool all_pass = true;
					for (int ps = 0; ps < view_number; ps++)
					{
						if (!Sind[ii].valid[ps])
						{
							all_pass = false;
							break;
						}
					}
					if (all_pass)
					{
						Sind[ii].valid_all = true;
					}
				}
				const unsigned nthreads = std::max(1u, std::thread::hardware_concurrency());
				tbb::task_arena arena(nthreads);

				// 每个工作线程复用一块 pixel_now，避免在每个像素内反复分配
				tbb::enumerable_thread_specific<std::vector<Point_2D_struct>> tls_pixels(
					[view_number] { return std::vector<Point_2D_struct>(view_number); });

				// 亲和分区器：提高迭代与线程的缓存亲和性（如负载非常均匀，也可改成 tbb::static_partitioner{}）
				tbb::affinity_partitioner ap;

				auto triangulate = [&](const std::vector<Point_2D_struct>& pixel_Now, const std::vector<Eigen::MatrixXf>& Proj) {
					if (params.D3_method == D3_re_method::HomSVD) {
						return cal_xyz_from_uv_in_Ncam_SVD(pixel_Now, Proj);
					}
					else {
						return cal_xyz_from_uv_in_Ncam(pixel_Now, Proj);
					}
					};
				arena.execute([&] {
					tbb::parallel_for(
						tbb::blocked_range2d<int>(
							0, mm_rows, 32,
							0, mm_cols, 32),
						[&](const tbb::blocked_range2d<int>& r) {
							auto& pixel_now = tls_pixels.local();  // 线程本地缓存，已预分配为 view_number

							for (int ii = r.rows().begin(); ii != r.rows().end(); ++ii) {
								for (int jj = r.cols().begin(); jj != r.cols().end(); ++jj) {
									auto& res = Result_Image->at_result(ii, jj);
									const bool valid_now = (Result_Image->at_result_valid(ii, jj) != false);
									if (valid_now) {
										res.valid_d = false;
									}
									else {
										continue;
									}
									bool all_pass = true;
									for (int ps = 0; ps < view_number; ++ps) {
										const auto& v = res.View[ps];
										if (v.valid) {
											pixel_now[ps].x = v.Cur_pixel.y;
											pixel_now[ps].y = v.Cur_pixel.x;
										}
										else {
											all_pass = false;
											break;
										}
									}
									if (!all_pass) continue;
									res.valid = true;
									const auto undispixel = Gen_Undistort(pixel_now, param, view_number);
									const auto p3 = triangulate(undispixel, Proj);
									res.Cur_xyz = p3;

									res.NCC_2d = res.View[0].NCC;
									res.Iter_2d = res.View[0].iter;

									float ncc_3d = 1.0f;
									int   iter_3d = 0; 
									for (int ps = 1; ps < view_number; ++ps) {
										const auto& v = res.View[ps];
										if (v.NCC < ncc_3d) ncc_3d = v.NCC;
										if (v.iter > iter_3d) iter_3d = v.iter;
									}
									res.NCC_3d = ncc_3d;
									res.Iter_3d = iter_3d;

									if (Result_Image->at_result_before_valid(ii, jj) != false &&
										Result_Image->at_result_befero(ii, jj).valid_d)
									{
										const auto& prev = Result_Image->at_result_befero(ii, jj);
										res.valid_d = true;
										res.Displace_xyz.x = res.Cur_xyz.x - prev.Cur_xyz.x;
										res.Displace_xyz.y = res.Cur_xyz.y - prev.Cur_xyz.y;
										res.Displace_xyz.z = res.Cur_xyz.z - prev.Cur_xyz.z;
									}
								}
							}
						},
						ap // 如你的负载非常均匀，可改成：tbb::static_partitioner{}
					);
					});
				Result_Image->valid_points = tbb::parallel_reduce(
					tbb::blocked_range<int>(0, mm_rows),
					0,
					[&](const tbb::blocked_range<int>& r, int local_sum) -> int {
						for (int ii = r.begin(); ii != r.end(); ++ii) {
							for (int jj = 0; jj < mm_cols; ++jj) {
								if (result_2d_flag->need_stop || Result_Image->need_stop) {
									continue;
								}
								if (Result_Image->at_result_valid(ii, jj) != false && Result_Image->at_result(ii, jj).valid) {
									local_sum++;
								}
							}
						}
						return local_sum;
					},
					std::plus<int>() // reduce 操作
				);
			}
			if (!params.D3_flag && params.cal_e)
			{
				if (result_2d_flag->need_stop || Result_Image->need_stop)
				{
					return;
				}
				calculation_strain_pixel_3d(Result_Image, params.strain_method, params.cal_e_r, params.interval, params.search_Step_N_strain);
			}
		}
		*cos_Time = cos_Time_all;
	}
	void DIC_algorithm::calculation_3D_global_point(Image2D* Ref_Image, std::vector<Image2D*> Cur_Image_view,
		std::vector<Camera_params> param, int view_number, std::vector<Sind_struct_3d>& Sind,
		std::vector<DIC_Result_3D_struct_point>* Result_Image,
		DIC_Params params, bool first_frame, long long* milliseconds, long long* cos_Time)
	{
		if (!(Ref_Image->GetDICparam() == params)
			|| (params.order == First_order && !(Ref_Image->hess_mat.hess_valid()))
			|| (params.order == Second_order && !(Ref_Image->hess_mat.hess2_valid()))
			|| (params.order == D32_mixed && (!(Ref_Image->hess_mat.hess2_valid()) || !(Ref_Image->hess_mat.hess_valid())))
			|| !Ref_Image->finished_hess || !Ref_Image->finished_inter)
		{
			Ref_Image->SetDICparam(params);
			Ref_Image->perform_interpcoef_for_ref();
			Ref_Image->perform_hess();
		}
		std::vector<Eigen::MatrixXf> Proj(view_number);

		for (int ps = 0; ps < view_number; ps++)
		{
			Proj[ps] = param[ps].Get_P_matrix();
		}
		auto Sind_copy = Sind;
		Sind.clear();
		switch (params.order)
		{
		case First_order:
			for (int ii = 0; ii < Sind_copy.size(); ii++)
			{
				if (Sind_copy[ii].pos.x >= 0 && Sind_copy[ii].pos.x < Ref_Image->hess_mat.height
					&& Sind_copy[ii].pos.y >= 0 && Sind_copy[ii].pos.y < Ref_Image->hess_mat.width)
				{
					if (Ref_Image->hess_mat.at_hess_valid(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y) && Ref_Image->hess_mat.at_hess(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
					{
						Sind.push_back(Sind_copy[ii]);
					}
				}
			}
			break;
		case Second_order:
			for (int ii = 0; ii < Sind_copy.size(); ii++)
			{
				if (Sind_copy[ii].pos.x >= 0 && Sind_copy[ii].pos.x < Ref_Image->hess_mat.height
					&& Sind_copy[ii].pos.y >= 0 && Sind_copy[ii].pos.y < Ref_Image->hess_mat.width)
				{
					if (Ref_Image->hess_mat.at_hess2_valid(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y) && Ref_Image->hess_mat.at_hess2(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
					{
						Sind.push_back(Sind_copy[ii]);
					}
				}
			}
			break;
		case D32_mixed:
			for (int ii = 0; ii < Sind_copy.size(); ii++)
			{
				if (Sind_copy[ii].pos.x >= 0 && Sind_copy[ii].pos.x < Ref_Image->hess_mat.height
					&& Sind_copy[ii].pos.y >= 0 && Sind_copy[ii].pos.y < Ref_Image->hess_mat.width)
				{
					if (Ref_Image->hess_mat.at_hess2_valid(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y) && Ref_Image->hess_mat.at_hess2(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
					{
						Sind.push_back(Sind_copy[ii]);
					}
				}
			}
			break;
		default:
			for (int ii = 0; ii < Sind_copy.size(); ii++)
			{
				if (Sind_copy[ii].pos.x >= 0 && Sind_copy[ii].pos.x < Ref_Image->hess_mat.height
					&& Sind_copy[ii].pos.y >= 0 && Sind_copy[ii].pos.y < Ref_Image->hess_mat.width)
				{
					if (Ref_Image->hess_mat.at_hess_valid(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y) && Ref_Image->hess_mat.at_hess(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
					{
						Sind.push_back(Sind_copy[ii]);
					}
				}
			}
			break;
		}

		float Num_weight = 0;
		int window_R = params.radius;
		int duak_R = window_R * window_R;
		Eigen::MatrixXf Cross_matrix = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		for (int pp = -window_R; pp < window_R + 1; ++pp)
		{
			for (int qq = -window_R; qq < window_R + 1; ++qq)
			{
				if (params.area_type == Window_Cross_type::Circle_type)
				{
					if ((pp * pp + qq * qq) <= duak_R)
					{
						Cross_matrix(pp + window_R, qq + window_R) = 1;
						Num_weight += 1.0;
					}
					else
					{
						Cross_matrix(pp + window_R, qq + window_R) = 0;
					}
				}
				if (params.area_type == Window_Cross_type::Square_type)
				{
					Cross_matrix(pp + window_R, qq + window_R) = 1;
					Num_weight += 1.0;
				}
			}
		}
		Eigen::MatrixXf delta_x_matrix = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf delta_y_matrix = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		for (int pp = (-window_R); pp < (+window_R + 1); pp++)
		{
			int index_x = pp + window_R;
			for (int qq = (-window_R); qq < (+window_R + 1); qq++)
			{
				int index_y = qq + window_R;
				if (Cross_matrix(index_x, index_y))
				{
					delta_x_matrix(index_x, index_y) = pp;
					delta_y_matrix(index_x, index_y) = qq;
				}
			}
		}
		for (int ps = 0; ps < view_number; ps++)
		{
			Cur_Image_view[ps]->SetDICparam(params);
			if (params.pre_cal || params.used_gpu) {
				Cur_Image_view[ps]->perform_interpcoef(true);
			}
			else {
				Cur_Image_view[ps]->perform_interpcoef(false);
			}
		}

		tbb::parallel_for(
			tbb::blocked_range2d<int, size_t>(0, view_number, 0, Sind.size()),
			[&](const tbb::blocked_range2d<int, size_t>& r) {
				for (int ps = r.rows().begin(); ps < r.rows().end(); ++ps) {
					for (size_t ii = r.cols().begin(); ii < r.cols().end(); ++ii) {

						calculation_sind_pixel_3d_point(
							Ref_Image,
							Cur_Image_view[ps],
							&Result_Image->at(ii).View[ps],
							Sind[ii],
							ps,
							Cross_matrix,
							Num_weight,
							params
						);

						if (Result_Image->at(ii).View[ps].valid) {

							Sind[ii].dicp[ps].Cur_pixel = Result_Image->at(ii).View[ps].Cur_pixel;
							Sind[ii].dicp[ps].Displace_pixel = Result_Image->at(ii).View[ps].Displace_pixel;
							Sind[ii].dicp[ps].dudp1 = Result_Image->at(ii).View[ps].dudp1;
							Sind[ii].dicp[ps].dudp2 = Result_Image->at(ii).View[ps].dudp2;
							Sind[ii].dicp[ps].dvdp1 = Result_Image->at(ii).View[ps].dvdp1;
							Sind[ii].dicp[ps].dvdp2 = Result_Image->at(ii).View[ps].dvdp2;
							Sind[ii].valid[ps] = true;

							Sind[ii].pos_view[ps].x = Sind[ii].dicp[ps].Cur_pixel.x;
							Sind[ii].pos_view[ps].y = Sind[ii].dicp[ps].Cur_pixel.y;
							for (int ci = -params.radius; ci <= params.radius; ++ci) {
								for (int cj = -params.radius; cj <= params.radius; ++cj) {
									int x = Sind[ii].pos_view[ps].x + ci;
									int y = Sind[ii].pos_view[ps].y + cj;

									if (x >= 0 && x < Cur_Image_view[ps]->eg_mat.rows() &&
										y >= 0 && y < Cur_Image_view[ps]->eg_mat.cols()) {
										Sind[ii].Update_map[ps](ci + params.radius, cj + params.radius) =
											Cur_Image_view[ps]->eg_mat(x, y);
									}
									else {
										Sind[ii].Update_map[ps](ci + params.radius, cj + params.radius) = 0.0f;
									}
								}
							}

						}
						else {
							Sind[ii].valid[ps] = false;
						}
					}
				}
			});
		for (int ii = 0; ii < Sind.size(); ii++)
		{
			bool all_pass = true;
			for (int ps = 1; ps < view_number; ps++)
			{
				if (!Sind[ii].valid[ps])
				{
					all_pass = false;
					break;
				}
			}
			if (all_pass)
			{
				Sind[ii].valid_all = true;
			}
		}
		auto triangulate = [&](const std::vector<Point_2D_struct>& pixel_Now, const std::vector<Eigen::MatrixXf>& Proj) {
			if (params.D3_method == D3_re_method::HomSVD) {
				return cal_xyz_from_uv_in_Ncam_SVD(pixel_Now, Proj);
			}
			else {
				return cal_xyz_from_uv_in_Ncam(pixel_Now, Proj);
			}
			};
#pragma omp parallel for schedule(dynamic)//collapse(2)
		for (int ii = 0; ii < Result_Image->size(); ii++)
		{
			bool all_pass = true;
			Result_Image->at(ii).valid_d = false;
			Result_Image->at(ii).valid = false;
			std::vector<Point_2D_struct> pixel_now(view_number);
			for (int ps = 0; ps < view_number; ps++)
			{
				if (Result_Image->at(ii).View[ps].valid)
				{
					pixel_now[ps].x = Result_Image->at(ii).View[ps].Cur_pixel.y;
					pixel_now[ps].y = Result_Image->at(ii).View[ps].Cur_pixel.x;
				}
				else
				{
					all_pass = false;
					break;
				}
			}
			if (all_pass)
			{
				auto undispixel = Gen_Undistort(pixel_now, param, view_number);
				Point_3D_struct p3 = triangulate(undispixel, Proj);
				Result_Image->at(ii).Cur_xyz = p3;
				if (Result_Image->at(ii).valid_ref)
				{
					Result_Image->at(ii).Displace_xyz = Point_3D_struct(Result_Image->at(ii).Ref_xyz.x - Result_Image->at(ii).Cur_xyz.x
						, Result_Image->at(ii).Ref_xyz.y - Result_Image->at(ii).Cur_xyz.y, Result_Image->at(ii).Ref_xyz.z - Result_Image->at(ii).Cur_xyz.z);
					Result_Image->at(ii).valid_d = true;
				}
				Result_Image->at(ii).valid = true;
				Result_Image->at(ii).NCC_2d = Result_Image->at(ii).View[0].NCC;
				float ncc_3d = 1;
				for (int ps = 1; ps < view_number; ps++)
				{
					ncc_3d = ncc_3d < Result_Image->at(ii).View[ps].NCC ? ncc_3d : Result_Image->at(ii).View[ps].NCC;
				}
				Result_Image->at(ii).NCC_3d = ncc_3d;
			}
		}
	}
	void DIC_algorithm::calculation_3D_global_point_vector(Image2D* Ref_Image, std::vector<std::vector<Image2D*>> Cur_Image_view,
		std::vector<Camera_params> param, int view_number, std::vector<Sind_struct_3d>& Sind,
		std::vector<DIC_Result_3D_struct_point>* Result_Image, std::vector<std::vector<DIC_Result_3D_struct_point>>* Result_Image_vector,
		DIC_Params params, bool first_frame, long long* milliseconds, long long* cos_Time)

	{
		if (!(Ref_Image->GetDICparam() == params)
			|| (params.order == First_order && !(Ref_Image->hess_mat.hess_valid()))
			|| (params.order == Second_order && !(Ref_Image->hess_mat.hess2_valid()))
			|| (params.order == D32_mixed && (!(Ref_Image->hess_mat.hess2_valid()) || !(Ref_Image->hess_mat.hess_valid())))
			|| !Ref_Image->finished_hess || !Ref_Image->finished_inter)
		{
			Ref_Image->SetDICparam(params);
			Ref_Image->perform_interpcoef_for_ref();
			Ref_Image->perform_hess();
		}
		std::vector<Eigen::MatrixXf> Proj(view_number);

		for (int ps = 0; ps < view_number; ps++)
		{
			Proj[ps] = param[ps].Get_P_matrix();
		}
		auto Sind_copy = Sind;
		Sind.clear();
		switch (params.order)
		{
		case First_order:
			for (int ii = 0; ii < Sind_copy.size(); ii++)
			{
				if (Sind_copy[ii].pos.x >= 0 && Sind_copy[ii].pos.x < Ref_Image->hess_mat.height
					&& Sind_copy[ii].pos.y >= 0 && Sind_copy[ii].pos.y < Ref_Image->hess_mat.width)
				{
					if (Ref_Image->hess_mat.at_hess_valid(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y) && Ref_Image->hess_mat.at_hess(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
					{
						Sind.push_back(Sind_copy[ii]);
					}
				}
			}
			break;
		case Second_order:
			for (int ii = 0; ii < Sind_copy.size(); ii++)
			{
				if (Sind_copy[ii].pos.x >= 0 && Sind_copy[ii].pos.x < Ref_Image->hess_mat.height
					&& Sind_copy[ii].pos.y >= 0 && Sind_copy[ii].pos.y < Ref_Image->hess_mat.width)
				{
					if (Ref_Image->hess_mat.at_hess2_valid(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y) && Ref_Image->hess_mat.at_hess2(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
					{
						Sind.push_back(Sind_copy[ii]);
					}
				}
			}
			break;
		case D32_mixed:
			for (int ii = 0; ii < Sind_copy.size(); ii++)
			{
				if (Sind_copy[ii].pos.x >= 0 && Sind_copy[ii].pos.x < Ref_Image->hess_mat.height
					&& Sind_copy[ii].pos.y >= 0 && Sind_copy[ii].pos.y < Ref_Image->hess_mat.width)
				{
					if (Ref_Image->hess_mat.at_hess2_valid(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y) && Ref_Image->hess_mat.at_hess2(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
					{
						Sind.push_back(Sind_copy[ii]);
					}
				}
			}
			break;
		default:
			for (int ii = 0; ii < Sind_copy.size(); ii++)
			{
				if (Sind_copy[ii].pos.x >= 0 && Sind_copy[ii].pos.x < Ref_Image->hess_mat.height
					&& Sind_copy[ii].pos.y >= 0 && Sind_copy[ii].pos.y < Ref_Image->hess_mat.width)
				{
					if (Ref_Image->hess_mat.at_hess_valid(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y) && Ref_Image->hess_mat.at_hess(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
					{
						Sind.push_back(Sind_copy[ii]);
					}
				}
			}
			break;
		}

		float Num_weight = 0;
		int window_R = params.radius;
		int duak_R = window_R * window_R;
		Eigen::MatrixXf Cross_matrix = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		for (int pp = -window_R; pp < window_R + 1; ++pp)
		{
			for (int qq = -window_R; qq < window_R + 1; ++qq)
			{
				if (params.area_type == Window_Cross_type::Circle_type)
				{
					if ((pp * pp + qq * qq) <= duak_R)
					{
						Cross_matrix(pp + window_R, qq + window_R) = 1;
						Num_weight += 1.0;
					}
					else
					{
						Cross_matrix(pp + window_R, qq + window_R) = 0;
					}
				}
				if (params.area_type == Window_Cross_type::Square_type)
				{
					Cross_matrix(pp + window_R, qq + window_R) = 1;
					Num_weight += 1.0;
				}
			}
		}
		Eigen::MatrixXf delta_x_matrix = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf delta_y_matrix = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		for (int pp = (-window_R); pp < (+window_R + 1); pp++)
		{
			int index_x = pp + window_R;
			for (int qq = (-window_R); qq < (+window_R + 1); qq++)
			{
				int index_y = qq + window_R;
				if (Cross_matrix(index_x, index_y))
				{
					delta_x_matrix(index_x, index_y) = pp;
					delta_y_matrix(index_x, index_y) = qq;
				}
			}
		}
		for (int ps = 0; ps < view_number; ps++)
		{
			for (int psc = 0; psc < Cur_Image_view[ps].size(); psc++)
			{
				Cur_Image_view[ps][psc]->SetDICparam(params);
				if (params.pre_cal || params.used_gpu) {
					Cur_Image_view[ps][psc]->perform_interpcoef(true);
				}
				else {
					Cur_Image_view[ps][psc]->perform_interpcoef(false);
				}
			}
		}
		int deep_quee = Cur_Image_view[0].size();
		Result_Image_vector->clear();
		Result_Image_vector->resize(Sind.size());
		for (int psc = 0; psc < Sind.size(); psc++)
		{
			Result_Image_vector->at(psc).resize(deep_quee);
		}
		tbb::parallel_for(
			tbb::blocked_range2d<int, size_t>(0, view_number, 0, Sind.size()),
			[&](const tbb::blocked_range2d<int, size_t>& r) {
				for (int ps = r.rows().begin(); ps < r.rows().end(); ++ps) {
					for (size_t ii = r.cols().begin(); ii < r.cols().end(); ++ii) {

						for (int psc = 0; psc < deep_quee; psc++)
						{
							calculation_sind_pixel_3d_point(
								Ref_Image,
								Cur_Image_view[ps][psc],
								&Result_Image->at(ii).View[ps],
								Sind[ii],
								ps,
								Cross_matrix,
								Num_weight,
								params
							);

							if (Result_Image->at(ii).View[ps].valid) {

								Sind[ii].dicp[ps].Cur_pixel = Result_Image->at(ii).View[ps].Cur_pixel;
								Sind[ii].dicp[ps].Displace_pixel = Result_Image->at(ii).View[ps].Displace_pixel;
								Sind[ii].dicp[ps].dudp1 = Result_Image->at(ii).View[ps].dudp1;
								Sind[ii].dicp[ps].dudp2 = Result_Image->at(ii).View[ps].dudp2;
								Sind[ii].dicp[ps].dvdp1 = Result_Image->at(ii).View[ps].dvdp1;
								Sind[ii].dicp[ps].dvdp2 = Result_Image->at(ii).View[ps].dvdp2;
								Sind[ii].valid[ps] = true;

								Sind[ii].pos_view[ps].x = Sind[ii].dicp[ps].Cur_pixel.x;
								Sind[ii].pos_view[ps].y = Sind[ii].dicp[ps].Cur_pixel.y;
								for (int ci = -params.radius; ci <= params.radius; ++ci) {
									for (int cj = -params.radius; cj <= params.radius; ++cj) {
										int x = Sind[ii].pos_view[ps].x + ci;
										int y = Sind[ii].pos_view[ps].y + cj;

										if (x >= 0 && x < Cur_Image_view[ps][psc]->eg_mat.rows() &&
											y >= 0 && y < Cur_Image_view[ps][psc]->eg_mat.cols()) {
											Sind[ii].Update_map[ps](ci + params.radius, cj + params.radius) =
												Cur_Image_view[ps][psc]->eg_mat(x, y);
										}
										else {
											Sind[ii].Update_map[ps](ci + params.radius, cj + params.radius) = 0.0f;
										}
									}
								}

							}
							else {
								Sind[ii].valid[ps] = false;
							}

							Sind[ii].dicp[ps].Cur_pixel = Result_Image->at(ii).View[ps].Cur_pixel;
							Sind[ii].dicp[ps].Displace_pixel = Result_Image->at(ii).View[ps].Displace_pixel;
							Sind[ii].dicp[ps].dudp1 = Result_Image->at(ii).View[ps].dudp1;
							Sind[ii].dicp[ps].dudp2 = Result_Image->at(ii).View[ps].dudp2;
							Sind[ii].dicp[ps].dvdp1 = Result_Image->at(ii).View[ps].dvdp1;
							Sind[ii].dicp[ps].dvdp2 = Result_Image->at(ii).View[ps].dvdp2;
							Sind[ii].valid[ps] = true;

							Result_Image_vector->at(ii).at(psc).View[ps] = Result_Image->at(ii).View[ps];
						}
					}
				}
			});
		auto triangulate = [&](const std::vector<Point_2D_struct>& pixel_Now, const std::vector<Eigen::MatrixXf>& Proj) {
			if (params.D3_method == D3_re_method::HomSVD) {
				return cal_xyz_from_uv_in_Ncam_SVD(pixel_Now, Proj);
			}
			else {
				return cal_xyz_from_uv_in_Ncam(pixel_Now, Proj);
			}
			};
		tbb::parallel_for(
			tbb::blocked_range2d<size_t, int>(0, Result_Image_vector->size(), 0, deep_quee),
			[&](const tbb::blocked_range2d<size_t, int>& range) {
				for (size_t ii = range.rows().begin(); ii < range.rows().end(); ++ii) {
					for (int psc = range.cols().begin(); psc < range.cols().end(); ++psc) {

						bool all_pass = true;
						std::vector<Point_2D_struct> pixel_now(view_number);
						for (int ps = 0; ps < view_number; ++ps) {
							const auto& view_data = Result_Image_vector->at(ii).at(psc).View[ps];
							if (view_data.valid) {
								pixel_now[ps].x = view_data.Cur_pixel.y;
								pixel_now[ps].y = view_data.Cur_pixel.x;
							}
							else {
								all_pass = false;
								break;
							}
						}

						if (all_pass) {
							auto undispixel = Gen_Undistort(pixel_now, param, view_number);
							auto p3 = triangulate(undispixel, Proj);

							Result_Image_vector->at(ii).at(psc).Cur_xyz = p3;
							Result_Image_vector->at(ii).at(psc).valid = true;

							if (Result_Image_vector->at(ii).at(psc).valid_ref) {
								Result_Image_vector->at(ii).at(psc).Displace_xyz = Point_3D_struct(
									Result_Image_vector->at(ii).at(psc).Ref_xyz.x - p3.x,
									Result_Image_vector->at(ii).at(psc).Ref_xyz.y - p3.y,
									Result_Image_vector->at(ii).at(psc).Ref_xyz.z - p3.z
								);
								Result_Image_vector->at(ii).at(psc).valid_d = true;
							}
							float ncc_3d = Result_Image_vector->at(ii).at(psc).View[0].NCC;
							for (int ps = 1; ps < view_number; ++ps) {
								float ncc = Result_Image_vector->at(ii).at(psc).View[ps].NCC;
								ncc_3d = std::min(ncc_3d, ncc);
							}
							Result_Image_vector->at(ii).at(psc).NCC_3d = ncc_3d;
						}
						else {
							Result_Image_vector->at(ii).at(psc).valid = false;
							Result_Image_vector->at(ii).at(psc).valid_d = false;
						}
					}
				}
			}
		);
		for (int psc = 0; psc < Result_Image->size(); psc++)
		{
			Result_Image->at(psc) = Result_Image_vector->at(psc).at(deep_quee - 1);
		}
		for (int ii = 0; ii < Sind.size(); ii++)
		{
			bool all_pass = true;
			for (int ps = 1; ps < view_number; ps++)
			{
				if (!Sind[ii].valid[ps])
				{
					all_pass = false;
					break;
				}
			}
			if (all_pass)
			{
				Sind[ii].valid_all = true;
			}
		}
	}
	void DIC_algorithm::calculation_2D_global_view(Image2D* Ref_Image, Image2D* Cur_Image, std::vector<Sind_struct_3d>& Sind
		, Image2D_Result* Result_Image, DIC_Params params, long long* milliseconds, long long* cos_Time)
	{
		Result_Image->valid_points = 0;
		Result_Image->interval = params.interval;
		Result_Image->interval_N = params.search_Step_N_strain;

		if (!(Ref_Image->GetDICparam() == params)
			|| (params.order == First_order && !(Ref_Image->hess_mat.hess_valid()))
			|| (params.order == Second_order && !(Ref_Image->hess_mat.hess2_valid()))
			|| (params.order == D32_mixed && (!(Ref_Image->hess_mat.hess2_valid()) || !(Ref_Image->hess_mat.hess_valid())))
			|| !Ref_Image->finished_hess || !Ref_Image->finished_inter)
		{
			Ref_Image->SetDICparam(params);
			Ref_Image->perform_interpcoef_for_ref();
			Ref_Image->perform_hess();
		}

		//if (!(Cur_Image->GetDICparam() == params))
		{
			Cur_Image->SetDICparam(params);

			if (params.pre_cal || params.used_gpu)
			{
				Cur_Image->perform_interpcoef(true);
			}
			else
			{
				Cur_Image->perform_interpcoef(false);
			}
		}
		if (Ref_Image->need_stop || Cur_Image->need_stop || Result_Image->need_stop)
		{
			return;
		}
		auto Sind_copy = Sind;
		Sind.clear();
		switch (params.order)
		{
		case First_order:
			for (int ii = 0; ii < Sind_copy.size(); ii++)
			{
				if (Sind_copy[ii].pos.x >= 0 && Sind_copy[ii].pos.x < Ref_Image->hess_mat.height
					&& Sind_copy[ii].pos.y >= 0 && Sind_copy[ii].pos.y < Ref_Image->hess_mat.width)
				{
					if (Ref_Image->hess_mat.at_hess_valid(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y)&& Ref_Image->hess_mat.at_hess(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
					{
						Sind.push_back(Sind_copy[ii]);
					}
				}
			}
			break;
		case Second_order:
			for (int ii = 0; ii < Sind_copy.size(); ii++)
			{
				if (Sind_copy[ii].pos.x >= 0 && Sind_copy[ii].pos.x < Ref_Image->hess_mat.height
					&& Sind_copy[ii].pos.y >= 0 && Sind_copy[ii].pos.y < Ref_Image->hess_mat.width)
				{
					if (Ref_Image->hess_mat.at_hess2_valid(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y)&& Ref_Image->hess_mat.at_hess2(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
					{
						Sind.push_back(Sind_copy[ii]);
					}
				}
			}
			break;
		case D32_mixed:
			for (int ii = 0; ii < Sind_copy.size(); ii++)
			{
				if (Sind_copy[ii].pos.x >= 0 && Sind_copy[ii].pos.x < Ref_Image->hess_mat.height
					&& Sind_copy[ii].pos.y >= 0 && Sind_copy[ii].pos.y < Ref_Image->hess_mat.width)
				{
					if (Ref_Image->hess_mat.at_hess_valid(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y)&& Ref_Image->hess_mat.at_hess(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
					{
						Sind.push_back(Sind_copy[ii]);
					}
				}
			}
			break;
		default:
			for (int ii = 0; ii < Sind_copy.size(); ii++)
			{
				if (Sind_copy[ii].pos.x >= 0 && Sind_copy[ii].pos.x < Ref_Image->hess_mat.height
					&& Sind_copy[ii].pos.y >= 0 && Sind_copy[ii].pos.y < Ref_Image->hess_mat.width)
				{
					if (Ref_Image->hess_mat.at_hess_valid(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y)&& Ref_Image->hess_mat.at_hess(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
					{
						Sind.push_back(Sind_copy[ii]);
					}
				}
			}
			break;
		}

		float Num_weight = 0;
		int window_R = params.radius;
		int duak_R = window_R * window_R;
		Eigen::MatrixXf Cross_matrix = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		for (int pp = -window_R; pp < window_R + 1; ++pp)
		{
			for (int qq = -window_R; qq < window_R + 1; ++qq)
			{
				if (params.area_type == Window_Cross_type::Circle_type)
				{
					if ((pp * pp + qq * qq) <= duak_R)
					{
						Cross_matrix(pp + window_R, qq + window_R) = 1;
						Num_weight += 1.0;
					}
					else
					{
						Cross_matrix(pp + window_R, qq + window_R) = 0;
					}
				}
				if (params.area_type == Window_Cross_type::Square_type)
				{
					Cross_matrix(pp + window_R, qq + window_R) = 1;
					Num_weight += 1.0;
				}
			}
		}

		Eigen::MatrixXf delta_x_matrix = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf delta_y_matrix = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		for (int pp = (-window_R); pp < (+window_R + 1); pp++)
		{
			int index_x = pp + window_R;
			for (int qq = (-window_R); qq < (+window_R + 1); qq++)
			{
				int index_y = qq + window_R;
				//if (Cross_matrix(index_x, index_y))
				{
					delta_x_matrix(index_x, index_y) = pp;
					delta_y_matrix(index_x, index_y) = qq;
				}
			}
		}
		tbb::parallel_for(tbb::blocked_range<size_t>(0, Sind.size()), [&](const tbb::blocked_range<size_t>& r) {
			for (size_t ii = r.begin(); ii < r.end(); ++ii) {
				if (Result_Image->need_stop) {
					continue;
				}

				calculation_sind_pixel_3d(Ref_Image, Cur_Image, Result_Image, Sind[ii], 0, Cross_matrix, Num_weight, params);

				if (Result_Image->at_result_valid(Sind[ii].pos.x, Sind[ii].pos.y) &&
					Result_Image->at_result(Sind[ii].pos.x, Sind[ii].pos.y).valid) {

					auto& result = Result_Image->at_result(Sind[ii].pos.x, Sind[ii].pos.y);
					Sind[ii].dicp[0] = result;
					Sind[ii].valid[0] = true;
					Sind[ii].pos_view[0].x = result.Cur_pixel.x;
					Sind[ii].pos_view[0].y = result.Cur_pixel.y;

					for (int ci = -params.radius; ci <= params.radius; ++ci) {
						for (int cj = -params.radius; cj <= params.radius; ++cj) {
							int x = Sind[ii].pos_view[0].x + ci;
							int y = Sind[ii].pos_view[0].y + cj;

							if (x >= 0 && x < Cur_Image->eg_mat.rows() &&
								y >= 0 && y < Cur_Image->eg_mat.cols()) {
								Sind[ii].Update_map[0](ci + params.radius, cj + params.radius) =
									Cur_Image->eg_mat(x, y);
							}
							else {
								Sind[ii].Update_map[0](ci + params.radius, cj + params.radius) = 0.0f;
							}
						}
					}
				}
				else {
					Sind[ii].valid[0] = false;
				}
			}
			});
		for (int ii = 0; ii < Sind.size(); ii++)
		{
			if (Sind[ii].valid[0])
			{
				Result_Image->valid_points++;
			}
		}
		if (Result_Image->need_stop)
		{
			return;
		}
		std::vector<Pixel_2D_struct> pos_link;
		for (int ii = 0; ii < Sind.size(); ii++)
		{
			if (Sind[ii].valid)
			{
				pos_link.push_back(Sind[ii].pos);
			}
		}
		*milliseconds = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
		if (!params.all_points)
		{
			switch (params.order)
			{
			case First_order:
				calculation_icgn_sind(Ref_Image, Cur_Image, Result_Image, pos_link, Cross_matrix, Num_weight, window_R
					, params.interval, params.search_R, params.Min_corr, params.Min_error, params.stop_g
					, params.max_iter, params.area_type, params.interpolation_base);
				break;
			case Second_order:
				calculation_icgn_sind2(Ref_Image, Cur_Image, Result_Image, pos_link, Cross_matrix, Num_weight, window_R
					, params.interval, params.search_R, params.Min_corr, params.Min_error, params.stop_g
					, params.max_iter, params.area_type, params.interpolation_base);
				break;
			case D32_mixed:
				calculation_icgn_sind(Ref_Image, Cur_Image, Result_Image, pos_link, Cross_matrix, Num_weight, window_R
					, params.interval, params.search_R, params.Min_corr, params.Min_error, params.stop_g
					, params.max_iter, params.area_type, params.interpolation_base);
				break;
			default:
				calculation_icgn_sind(Ref_Image, Cur_Image, Result_Image, pos_link, Cross_matrix, Num_weight, window_R
					, params.interval, params.search_R, params.Min_corr, params.Min_error, params.stop_g
					, params.max_iter, params.area_type, params.interpolation_base);
				break;
			}
		}
		*cos_Time = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - *milliseconds;
		*milliseconds = 0;
		if (params.guess && !Result_Image->need_stop)
		{
			calculation_guess_pixel(Ref_Image, Result_Image, Cross_matrix, Num_weight, window_R, params.interval);
		}
	}
	void DIC_algorithm::calculation_3D_global_view(Image2D* Ref_Image, Image2D* Cur_Image, bool first_frame, Camera_params param_L
		, Camera_params param_R, std::vector<Sind_struct_3d>& Sind, int view_index,
		Image2D_Result* Result_Image, DIC_Params params, long long* milliseconds, long long* cos_Time)
	{

		Result_Image->valid_points = 0;
		Result_Image->interval = params.interval;
		Result_Image->interval_N = params.search_Step_N_strain;

		if (!(Ref_Image->GetDICparam() == params)
			|| (params.order == First_order && !(Ref_Image->hess_mat.hess_valid()))
			|| (params.order == Second_order && !(Ref_Image->hess_mat.hess2_valid()))
			|| (params.order == D32_mixed && (!(Ref_Image->hess_mat.hess2_valid()) || !(Ref_Image->hess_mat.hess_valid())))
			|| !Ref_Image->finished_hess || !Ref_Image->finished_inter)
		{
			Ref_Image->SetDICparam(params);
			Ref_Image->perform_interpcoef_for_ref();
			Ref_Image->perform_hess();
		}
		Cur_Image->SetDICparam(params);
		if (params.pre_cal || params.used_gpu)
		{
			Cur_Image->perform_interpcoef(true);
		}
		else
		{
			Cur_Image->perform_interpcoef(false);
		}

		if (Ref_Image->need_stop || Cur_Image->need_stop || Result_Image->need_stop)
		{
			return;
		}

		auto Sind_copy = Sind;
		Sind.clear();
		switch (params.order)
		{
		case First_order:
			for (int ii = 0; ii < Sind_copy.size(); ii++)
			{
				if (Sind_copy[ii].pos.x >= 0 && Sind_copy[ii].pos.x < Ref_Image->hess_mat.height
					&& Sind_copy[ii].pos.y >= 0 && Sind_copy[ii].pos.y < Ref_Image->hess_mat.width)
				{
					if (Ref_Image->hess_mat.at_hess_valid(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y)&& Ref_Image->hess_mat.at_hess(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
					{
						Sind.push_back(Sind_copy[ii]);
					}
				}
			}
			break;
		case Second_order:
			for (int ii = 0; ii < Sind_copy.size(); ii++)
			{
				if (Sind_copy[ii].pos.x >= 0 && Sind_copy[ii].pos.x < Ref_Image->hess_mat.height
					&& Sind_copy[ii].pos.y >= 0 && Sind_copy[ii].pos.y < Ref_Image->hess_mat.width)
				{
					if (Ref_Image->hess_mat.at_hess2_valid(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y)&& Ref_Image->hess_mat.at_hess2(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
					{
						Sind.push_back(Sind_copy[ii]);
					}
				}
			}
			break;
		case D32_mixed:
			for (int ii = 0; ii < Sind_copy.size(); ii++)
			{
				if (Sind_copy[ii].pos.x >= 0 && Sind_copy[ii].pos.x < Ref_Image->hess_mat.height
					&& Sind_copy[ii].pos.y >= 0 && Sind_copy[ii].pos.y < Ref_Image->hess_mat.width)
				{
					if (Ref_Image->hess_mat.at_hess2_valid(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y)&& Ref_Image->hess_mat.at_hess2(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
					{
						Sind.push_back(Sind_copy[ii]);
					}
				}
			}
			break;
		default:
			for (int ii = 0; ii < Sind_copy.size(); ii++)
			{
				if (Sind_copy[ii].pos.x >= 0 && Sind_copy[ii].pos.x < Ref_Image->hess_mat.height
					&& Sind_copy[ii].pos.y >= 0 && Sind_copy[ii].pos.y < Ref_Image->hess_mat.width)
				{
					if (Ref_Image->hess_mat.at_hess_valid(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y)&& Ref_Image->hess_mat.at_hess(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
					{
						Sind.push_back(Sind_copy[ii]);
					}
				}
			}
			break;
		}

		float Num_weight = 0;
		int window_R = params.radius;
		int duak_R = window_R * window_R;
		Eigen::MatrixXf Cross_matrix = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		for (int pp = -window_R; pp < window_R + 1; ++pp)
		{
			for (int qq = -window_R; qq < window_R + 1; ++qq)
			{
				if (params.area_type == Window_Cross_type::Circle_type)
				{
					if ((pp * pp + qq * qq) <= duak_R)
					{
						Cross_matrix(pp + window_R, qq + window_R) = 1;
						Num_weight += 1.0;
					}
					else
					{
						Cross_matrix(pp + window_R, qq + window_R) = 0;
					}
				}
				if (params.area_type == Window_Cross_type::Square_type)
				{
					Cross_matrix(pp + window_R, qq + window_R) = 1;
					Num_weight += 1.0;
				}
			}
		}
		Eigen::MatrixXf New_cur_matrix = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf Diff_std = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf Def_du = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf Def_dv = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf Def_dup1 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf Def_dup2 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf Def_dvp1 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf Def_dvp2 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf Def_dup3 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf Def_dup4 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf Def_dup5 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf Def_dvp3 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf Def_dvp4 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf Def_dvp5 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf norm_diff_matrix = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf sub_diff_matrix = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf delta_x_matrix = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf delta_y_matrix = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		for (int pp = (-window_R); pp < (+window_R + 1); pp++)
		{
			int index_x = pp + window_R;
			for (int qq = (-window_R); qq < (+window_R + 1); qq++)
			{
				int index_y = qq + window_R;
				if (Cross_matrix(index_x, index_y))
				{
					delta_x_matrix(index_x, index_y) = pp;
					delta_y_matrix(index_x, index_y) = qq;
				}
			}
		}
		Eigen::MatrixXf Proj_m = param_R.Get_F_matrix_from(param_L);
		if (first_frame)
		{
			for (int ii = 0; ii < Sind.size(); ii++)
			{
				if (Result_Image->need_stop)
				{
					return;
				}
				calculation_initial_pixel_view(Ref_Image, Cur_Image, param_L, param_R
					, Proj_m, param_R.relate_angle_z / 180.0 * M_PI, Result_Image, Sind[ii], view_index, Cross_matrix, Num_weight, params);
				if (Result_Image->at_result_valid(Sind[ii].pos.x, Sind[ii].pos.y) != false
					&& Result_Image->at_result(Sind[ii].pos.x, Sind[ii].pos.y).valid)
				{
					Sind[ii].dicp[view_index] = Result_Image->at_result(Sind[ii].pos.x, Sind[ii].pos.y);
					Sind[ii].valid[view_index] = true;
					if (first_frame)
					{
						Point_2D_struct point_lu(Sind[ii].pos.y, Sind[ii].pos.x);
						Point_2D_struct point_l = Gen_Undistort_pixel(point_lu, param_L);
						Point_2D_struct point_ru(Sind[ii].dicp[view_index].Cur_pixel.y, Sind[ii].dicp[view_index].Cur_pixel.x);
						Point_2D_struct point_r = Gen_Undistort_pixel(point_ru, param_R);
						float a_ini = Proj_m(0, 0) * point_l.x + Proj_m(0, 1) * point_l.y + Proj_m(0, 2);
						float b_ini = Proj_m(1, 0) * point_l.x + Proj_m(1, 1) * point_l.y + Proj_m(1, 2);
						float c_ini = Proj_m(2, 0) * point_l.x + Proj_m(2, 1) * point_l.y + Proj_m(2, 2);
						float nu_ini = a_ini * a_ini + b_ini * b_ini;
						nu_ini = nu_ini ? 1. / sqrt(nu_ini) : 1.;
						a_ini *= nu_ini; b_ini *= nu_ini; c_ini *= nu_ini;
						float x_view = point_r.x;
						float y_view = point_r.y;
						Sind[ii].dis_ep[view_index] = abs(x_view * a_ini + y_view * b_ini + c_ini) / sqrt(a_ini * a_ini + b_ini * b_ini);
					}
					Sind[ii].pos_view[view_index].x = Sind[ii].dicp[view_index].Cur_pixel.x;
					Sind[ii].pos_view[view_index].y = Sind[ii].dicp[view_index].Cur_pixel.y;
					Sind[ii].valid[view_index] = true;
					for (int ci = -params.radius; ci <= params.radius; ci++)
					{
						for (int cj = -params.radius; cj <= params.radius; cj++)
						{
							int x = Sind[ii].pos_view[view_index].x + ci;
							int y = Sind[ii].pos_view[view_index].y + cj;
							if (x >= 0 && x < Cur_Image->eg_mat.rows() &&
								y >= 0 && y < Cur_Image->eg_mat.cols())
							{
								Sind[ii].Update_map[view_index](ci + params.radius, cj + params.radius) =
									Cur_Image->eg_mat(x, y);
							}
							else
							{
								Sind[ii].Update_map[view_index](ci + params.radius, cj + params.radius) = 0.0f;
							}
						}
					}
					Result_Image->valid_points++;
				}
				else
				{
					Sind[ii].valid[view_index] = false;
				}
			}
		}
		else
		{

			tbb::parallel_for(tbb::blocked_range<size_t>(0, Sind.size()), [&](const tbb::blocked_range<size_t>& r) {
				for (size_t ii = r.begin(); ii < r.end(); ++ii) {
					if (Result_Image->need_stop) {
						continue; 
					}

					calculation_sind_pixel_3d(Ref_Image, Cur_Image, Result_Image, Sind[ii], view_index, Cross_matrix, Num_weight, params);

					if (Result_Image->at_result_valid(Sind[ii].pos.x, Sind[ii].pos.y) &&
						Result_Image->at_result(Sind[ii].pos.x, Sind[ii].pos.y).valid) {

						auto& result = Result_Image->at_result(Sind[ii].pos.x, Sind[ii].pos.y);
						Sind[ii].dicp[view_index] = result;
						Sind[ii].valid[view_index] = true;
						Sind[ii].pos_view[view_index].x = result.Cur_pixel.x;
						Sind[ii].pos_view[view_index].y = result.Cur_pixel.y;

						for (int ci = -params.radius; ci <= params.radius; ++ci) {
							for (int cj = -params.radius; cj <= params.radius; ++cj) {
								int x = Sind[ii].pos_view[view_index].x + ci;
								int y = Sind[ii].pos_view[view_index].y + cj;

								if (x >= 0 && x < Cur_Image->eg_mat.rows() &&
									y >= 0 && y < Cur_Image->eg_mat.cols()) {
									Sind[ii].Update_map[view_index](ci + params.radius, cj + params.radius) =
										Cur_Image->eg_mat(x, y);
								}
								else {
									Sind[ii].Update_map[view_index](ci + params.radius, cj + params.radius) = 0.0f;
								}
							}
						}

					}
					else {
						Sind[ii].valid[view_index] = false;
					}
				}
				});
			for (int ii = 0; ii < Sind.size(); ii++)
			{
				if(Sind[ii].valid[view_index])
				{
					Result_Image->valid_points++;
				}
			}
		}

		if (Result_Image->need_stop)
		{
			return;
		}
		std::vector<Pixel_2D_struct> pos_link;
		for (int ii = 0; ii < Sind.size(); ii++)
		{
			if (Sind[ii].valid[view_index])
			{
				pos_link.push_back(Sind[ii].pos);
			}
		}

		*milliseconds = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
		if (!params.all_points)
		{
			switch (params.order)
			{
			case First_order:
				calculation_icgn_sind(Ref_Image, Cur_Image, Result_Image, pos_link, Cross_matrix, Num_weight, window_R
					, params.interval, params.search_R, params.Min_corr, params.Min_error, params.stop_g
					, params.max_iter, params.area_type, params.interpolation_base);
				break;
			case Second_order:
				calculation_icgn_sind2(Ref_Image, Cur_Image, Result_Image, pos_link, Cross_matrix, Num_weight, window_R
					, params.interval, params.search_R, params.Min_corr, params.Min_error, params.stop_g
					, params.max_iter, params.area_type, params.interpolation_base);
				break;
			case D32_mixed:
				calculation_icgn_sind2(Ref_Image, Cur_Image, Result_Image, pos_link, Cross_matrix, Num_weight, window_R
					, params.interval, params.search_R, params.Min_corr, params.Min_error, params.stop_g
					, params.max_iter, params.area_type, params.interpolation_base);
				break;
			default:
				calculation_icgn_sind(Ref_Image, Cur_Image, Result_Image, pos_link, Cross_matrix, Num_weight, window_R
					, params.interval, params.search_R, params.Min_corr, params.Min_error, params.stop_g
					, params.max_iter, params.area_type, params.interpolation_base);
				break;
			}
		}
		*cos_Time = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - *milliseconds;
		*milliseconds = 0;

		if (params.guess && !Result_Image->need_stop)
		{
			calculation_guess_pixel(Ref_Image, Result_Image, Cross_matrix, Num_weight, window_R, params.interval);
		}
	}
	void DIC_algorithm::calculation_sind_pixel(Image2D* Ref_Image, Image2D* Cur_Image, Image2D_Result* Result_Image
		, Sind_struct& sind_now, const Eigen::MatrixXf& Cross_matrix, const int& Num_weight, const DIC_Params& params)
	{
		int ii = sind_now.pos.x;
		int jj = sind_now.pos.y;
		int ii_new = sind_now.pos_view.x;
		int jj_new = sind_now.pos_view.y;
		int window_R = params.radius;
		int search_R = params.search_R;
		int search_step = params.search_Step;
		float Min_corr = params.Min_corr;
		Result_Image->at_result(ii_new, jj_new).valid = false;
		Result_Image->at_result(ii_new, jj_new).valid_first = false;


		if ((Ref_Image->hess_mat.hess_valid() && Ref_Image->hess_mat.at_hess_valid(ii, jj) && Ref_Image->hess_mat.at_hess(ii, jj).valid)
			|| (Ref_Image->hess_mat.hess2_valid() && Ref_Image->hess_mat.at_hess2_valid(ii, jj) && Ref_Image->hess_mat.at_hess2(ii, jj).valid))
		{
			if (sind_now.Dis_map.cols() != Cross_matrix.rows() || sind_now.Dis_map.cols() != Cross_matrix.cols())
			{
				sind_now.Dis_map.resize(Cross_matrix.rows(), Cross_matrix.cols());
			}
			float mean_cc = sind_now.Update_map.array().mean();
			for (int pp = 0; pp < window_R * 2 + 1; pp++)
			{
				for (int qq =  0; qq < window_R * 2 + 1; qq++)
				{
					sind_now.Dis_map(pp, qq) =
						sind_now.Update_map(pp, qq) - mean_cc;
				}
			}
			int left_pixel = jj_new - search_R;
			int up_pixel = ii_new - search_R;
			int right_pixel = jj_new + search_R;
			int down_pixel = ii_new + search_R;
			left_pixel = left_pixel < window_R ? window_R : left_pixel;
			up_pixel = up_pixel < window_R ? window_R : up_pixel;
			right_pixel = right_pixel > (Ref_Image->eg_mat.cols() - 1 - window_R) ? (Ref_Image->eg_mat.cols() - 1 - window_R) : right_pixel;
			down_pixel = down_pixel > (Ref_Image->eg_mat.rows() - 1 - window_R) ? (Ref_Image->eg_mat.rows() - 1 - window_R) : down_pixel;

			int pixel_x = 0;
			int pixel_y = 0;
			float max_corr = 0;
			float sum_r = sind_now.Dis_map.array().square().sum();
			// 并行化外部循环
//#pragma omp parallel for collapse(2) shared(pixel_x, pixel_y) 
			for (int pp = left_pixel; pp <= right_pixel; pp += search_step)
			{
				for (int qq = up_pixel; qq <= down_pixel; qq += search_step)
				{
					float sum_mm = 0, sum_c = 0;
					float mean_val_temp = Cur_Image->get_mean_pixel(qq, pp);
					// 内部循环不能并行化，因为它们依赖于外部循环的结果
					for (int tt = pp - window_R; tt <= pp + window_R; tt++)
					{
						for (int ss = qq - window_R; ss <= qq + window_R; ss++)
						{
							float sub_ref = sind_now.Dis_map(ss - qq + window_R, tt - pp + window_R);
							float sub_cur = Cur_Image->eg_mat(ss, tt) - mean_val_temp;
							sum_mm += sub_ref * sub_cur;
							sum_c += sub_cur * sub_cur;
						}
					}
					float corr_now = sum_mm / sqrt(sum_r * sum_c);

//#pragma omp critical
					if (corr_now > max_corr)
					{
						max_corr = corr_now;
						pixel_x = qq;
						pixel_y = pp;
					}
				}
			}

			if (max_corr > params.Min_error)
			{
				DIC_Result_2D_struct opt_dic_result_temp;
				opt_dic_result_temp.Cur_pixel.x = pixel_x;
				opt_dic_result_temp.Cur_pixel.y = pixel_y;
				opt_dic_result_temp.Displace_pixel.x = pixel_x - ii;
				opt_dic_result_temp.Displace_pixel.y = pixel_y - jj;

				opt_dic_result_temp.dvdp1 = sind_now.dic_p.dvdp1;
				opt_dic_result_temp.dvdp2 = sind_now.dic_p.dvdp2;
				opt_dic_result_temp.dudp1 = sind_now.dic_p.dudp1;
				opt_dic_result_temp.dudp2 = sind_now.dic_p.dudp2;
				switch (params.order)
				{

				case First_order:
					calculation_icgn_pixel_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
						, jj, Cross_matrix, Num_weight, window_R
						, params.search_R, params.Min_corr, params.Min_error
						, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
					break;
				case Second_order:
					calculation_icgn_pixel2_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
						, jj, Cross_matrix, Num_weight, window_R
						, params.search_R, params.Min_corr, params.Min_error
						, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
					break;
				case D32_mixed:
					calculation_icgn_pixel2_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
						, jj, Cross_matrix, Num_weight, window_R
						, params.search_R, params.Min_corr, params.Min_error
						, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
					break;
				default:
					calculation_icgn_pixel_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
						, jj, Cross_matrix, Num_weight, window_R
						, params.search_R, params.Min_corr, params.Min_error
						, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
					break;
				}
				if (opt_dic_result_temp.NCC > params.Min_corr)
				{
					Result_Image->at_result(ii, jj) = opt_dic_result_temp;
				}
				else if(sind_now.valid)
				{
					opt_dic_result_temp.Displace_pixel.x = pixel_x - ii;
					opt_dic_result_temp.Displace_pixel.y = pixel_y - jj;
					opt_dic_result_temp.dvdp1 = 0;
					opt_dic_result_temp.dvdp2 = 0;
					opt_dic_result_temp.dudp1 = 0;
					opt_dic_result_temp.dudp2 = 0;
					switch (params.order)
					{

					case First_order:
						calculation_icgn_pixel_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
							, jj, Cross_matrix, Num_weight, window_R
							, params.search_R, params.Min_corr, params.Min_error
							, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
						break;
					case Second_order:
						calculation_icgn_pixel2_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
							, jj, Cross_matrix, Num_weight, window_R
							, params.search_R, params.Min_corr, params.Min_error
							, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
						break;
					case D32_mixed:
						calculation_icgn_pixel2_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
							, jj, Cross_matrix, Num_weight, window_R
							, params.search_R, params.Min_corr, params.Min_error
							, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
						break;
					default:
						calculation_icgn_pixel_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
							, jj, Cross_matrix, Num_weight, window_R
							, params.search_R, params.Min_corr, params.Min_error
							, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
						break;
					}
					if (opt_dic_result_temp.NCC > params.Min_corr)
					{
						Result_Image->at_result(ii, jj) = opt_dic_result_temp;
					}
				}
			}
		}
	}

	void DIC_algorithm::calculation_sind_pixel_3d(Image2D* Ref_Image, Image2D* Cur_Image, Image2D_Result* Result_Image
		, Sind_struct_3d& sind_now, int view_number, const Eigen::MatrixXf& Cross_matrix, const int& Num_weight, const DIC_Params& params)
	{
		int ii = sind_now.pos.x;
		int jj = sind_now.pos.y;
		int ii_new = sind_now.pos_view[view_number].x;
		int jj_new = sind_now.pos_view[view_number].y;
		int window_R = params.radius;
		int search_R = params.search_R;
		int search_step = params.search_Step;
		float Min_corr = params.Min_corr;
		Result_Image->at_result(ii_new, jj_new).valid = false;
		Result_Image->at_result(ii_new, jj_new).valid_first = false;


		if ((Ref_Image->hess_mat.hess_valid() && Ref_Image->hess_mat.at_hess_valid(ii, jj) && Ref_Image->hess_mat.at_hess(ii, jj).valid)
			|| (Ref_Image->hess_mat.hess2_valid() && Ref_Image->hess_mat.at_hess2_valid(ii, jj) && Ref_Image->hess_mat.at_hess2(ii, jj).valid))
		{
			if (sind_now.Dis_map[view_number].cols() != Cross_matrix.rows() || sind_now.Dis_map[view_number].cols() != Cross_matrix.cols())
			{
				sind_now.Dis_map[view_number].resize(Cross_matrix.rows(), Cross_matrix.cols());
			}
			float mean_cc = sind_now.Update_map[view_number].array().mean();
			for (int pp = 0; pp < window_R * 2 + 1; pp++)
			{
				for (int qq = 0; qq < window_R * 2 + 1; qq++)
				{
					sind_now.Dis_map[view_number](pp, qq) =
						sind_now.Update_map[view_number](pp, qq) - mean_cc;
				}
			}
			int left_pixel = jj_new - search_R;
			int up_pixel = ii_new - search_R;
			int right_pixel = jj_new + search_R;
			int down_pixel = ii_new + search_R;
			left_pixel = left_pixel < window_R ? window_R : left_pixel;
			up_pixel = up_pixel < window_R ? window_R : up_pixel;
			right_pixel = right_pixel > (Ref_Image->eg_mat.cols() - 1 - window_R) ? (Ref_Image->eg_mat.cols() - 1 - window_R) : right_pixel;
			down_pixel = down_pixel > (Ref_Image->eg_mat.rows() - 1 - window_R) ? (Ref_Image->eg_mat.rows() - 1 - window_R) : down_pixel;

			int pixel_x = 0;
			int pixel_y = 0;
			float max_corr = 0;
			float sum_r = sind_now.Dis_map[view_number].array().square().sum();
			// 并行化外部循环
#pragma omp parallel for collapse(2) shared(pixel_x, pixel_y) 
			for (int pp = left_pixel; pp <= right_pixel; pp += search_step)
			{
				for (int qq = up_pixel; qq <= down_pixel; qq += search_step)
				{
					float sum_mm = 0, sum_c = 0;
					float mean_val_temp = Cur_Image->get_mean_pixel(qq, pp);
					// 内部循环不能并行化，因为它们依赖于外部循环的结果
					for (int tt = pp - window_R; tt <= pp + window_R; tt++)
					{
						for (int ss = qq - window_R; ss <= qq + window_R; ss++)
						{
							float sub_ref = sind_now.Dis_map[view_number](ss - qq + window_R, tt - pp + window_R);
							float sub_cur = Cur_Image->eg_mat(ss, tt) - mean_val_temp;
							sum_mm += sub_ref * sub_cur;
							sum_c += sub_cur * sub_cur;
						}
					}
					float corr_now = sum_mm / sqrt(sum_r * sum_c);

#pragma omp critical
					if (corr_now > max_corr)
					{
						max_corr = corr_now;
						pixel_x = qq;
						pixel_y = pp;
					}
				}
			}

			if (max_corr > params.Min_error)
			{
				DIC_Result_2D_struct opt_dic_result_temp;
				opt_dic_result_temp.Cur_pixel.x = pixel_x;
				opt_dic_result_temp.Cur_pixel.y = pixel_y;
				opt_dic_result_temp.Displace_pixel.x = pixel_x - ii;
				opt_dic_result_temp.Displace_pixel.y = pixel_y - jj;

				opt_dic_result_temp.dvdp1 = sind_now.dicp[view_number].dvdp1;
				opt_dic_result_temp.dvdp2 = sind_now.dicp[view_number].dvdp2;
				opt_dic_result_temp.dudp1 = sind_now.dicp[view_number].dudp1;
				opt_dic_result_temp.dudp2 = sind_now.dicp[view_number].dudp2;
				switch (params.order)
				{

				case First_order:
					calculation_icgn_pixel_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
						, jj, Cross_matrix, Num_weight, window_R
						, params.search_R, params.Min_corr, params.Min_error
						, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
					break;
				case Second_order:
					calculation_icgn_pixel2_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
						, jj, Cross_matrix, Num_weight, window_R
						, params.search_R, params.Min_corr, params.Min_error
						, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
					break;
				case D32_mixed:
					calculation_icgn_pixel2_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
						, jj, Cross_matrix, Num_weight, window_R
						, params.search_R, params.Min_corr, params.Min_error
						, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
					break;
				default:
					calculation_icgn_pixel_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
						, jj, Cross_matrix, Num_weight, window_R
						, params.search_R, params.Min_corr, params.Min_error
						, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
					break;
				}
				if (opt_dic_result_temp.NCC > params.Min_corr)
				{
					Result_Image->at_result(ii, jj) = opt_dic_result_temp;
				}
				else if (sind_now.valid[view_number])
				{
					opt_dic_result_temp.Displace_pixel.x = pixel_x - ii;
					opt_dic_result_temp.Displace_pixel.y = pixel_y - jj;
					opt_dic_result_temp.dvdp1 = 0;
					opt_dic_result_temp.dvdp2 = 0;
					opt_dic_result_temp.dudp1 = 0;
					opt_dic_result_temp.dudp2 = 0;
					switch (params.order)
					{

					case First_order:
						calculation_icgn_pixel_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
							, jj, Cross_matrix, Num_weight, window_R
							, params.search_R, params.Min_corr, params.Min_error
							, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
						break;
					case Second_order:
						calculation_icgn_pixel2_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
							, jj, Cross_matrix, Num_weight, window_R
							, params.search_R, params.Min_corr, params.Min_error
							, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
						break;
					case D32_mixed:
						calculation_icgn_pixel2_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
							, jj, Cross_matrix, Num_weight, window_R
							, params.search_R, params.Min_corr, params.Min_error
							, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
						break;
					default:
						calculation_icgn_pixel_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
							, jj, Cross_matrix, Num_weight, window_R
							, params.search_R, params.Min_corr, params.Min_error
							, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
						break;
					}
					if (opt_dic_result_temp.NCC > params.Min_corr)
					{
						Result_Image->at_result(ii, jj) = opt_dic_result_temp;
					}
				}
			}
		}
	}
	void DIC_algorithm::calculation_sind_pixel_point(Image2D* Ref_Image, Image2D* Cur_Image, DIC_Result_2D_struct_point* Result_Image
		, Sind_struct& sind_now, const Eigen::MatrixXf& Cross_matrix, const int& Num_weight, const DIC_Params& params)
	{
		int ii = sind_now.pos.x;
		int jj = sind_now.pos.y;
		int ii_new = sind_now.pos_view.x;
		int jj_new = sind_now.pos_view.y;
		int window_R = params.radius;
		int search_R = params.search_R;
		int search_step = params.search_Step;
		float Min_corr = params.Min_corr;
		int win_size = window_R * 2 + 1;
		Result_Image->valid = false;

		if ((Ref_Image->hess_mat.hess_valid() && Ref_Image->hess_mat.at_hess_valid(ii, jj) && Ref_Image->hess_mat.at_hess(ii, jj).valid)
			|| (Ref_Image->hess_mat.hess2_valid() && Ref_Image->hess_mat.at_hess2_valid(ii, jj) && Ref_Image->hess_mat.at_hess2(ii, jj).valid))
		{
			if (sind_now.Dis_map.cols() != Cross_matrix.rows() || sind_now.Dis_map.cols() != Cross_matrix.cols())
			{
				sind_now.Dis_map.resize(Cross_matrix.rows(), Cross_matrix.cols());
			}
			float mean_cc = sind_now.Update_map.array().mean();
			for (int pp = 0; pp < win_size; pp++)
			{
				for (int qq = 0; qq < win_size; qq++)
				{
					sind_now.Dis_map(pp, qq) =
						sind_now.Update_map(pp, qq) - mean_cc;
				}
			}
			int left_pixel = jj_new - search_R;
			int up_pixel = ii_new - search_R;
			int right_pixel = jj_new + search_R;
			int down_pixel = ii_new + search_R;
			left_pixel = left_pixel < window_R ? window_R : left_pixel;
			up_pixel = up_pixel < window_R ? window_R : up_pixel;
			right_pixel = right_pixel > (Ref_Image->eg_mat.cols() - 1 - window_R) ? (Ref_Image->eg_mat.cols() - 1 - window_R) : right_pixel;
			down_pixel = down_pixel > (Ref_Image->eg_mat.rows() - 1 - window_R) ? (Ref_Image->eg_mat.rows() - 1 - window_R) : down_pixel;

			int pixel_x = 0;
			int pixel_y = 0;
			float max_corr = 0;
			float sum_r = sind_now.Dis_map.array().square().sum();
			Eigen::MatrixXf cur_block;
			// 并行化外部循环
			for (int pp = left_pixel; pp <= right_pixel; pp += search_step)
			{
				for (int qq = up_pixel; qq <= down_pixel; qq += search_step)
				{
					float sum_mm = 0, sum_c = 0;

					cur_block = Cur_Image->eg_mat.block(qq - window_R, pp - window_R, win_size, win_size);
					float mean_val_temp = cur_block.mean();
					cur_block = cur_block.array() - mean_val_temp;
					sum_mm = (sind_now.Dis_map.array() * cur_block.array()).sum();
					sum_c = (cur_block.array().square()).sum();
					float corr_now = sum_mm / std::sqrt(sum_r * sum_c);

					if (corr_now > max_corr)
					{
						max_corr = corr_now;
						pixel_x = qq;
						pixel_y = pp;
					}
				}
			}


			if (max_corr > params.Min_error)
			{
				DIC_Result_2D_struct opt_dic_result_temp;
				opt_dic_result_temp.Cur_pixel.x = pixel_x;
				opt_dic_result_temp.Cur_pixel.y = pixel_y;
				opt_dic_result_temp.Displace_pixel.x = pixel_x - ii;
				opt_dic_result_temp.Displace_pixel.y = pixel_y - jj;
				opt_dic_result_temp.NCC = 0;

				opt_dic_result_temp.dvdp1 = sind_now.dic_p.dvdp1;
				opt_dic_result_temp.dvdp2 = sind_now.dic_p.dvdp2;
				opt_dic_result_temp.dudp1 = sind_now.dic_p.dudp1;
				opt_dic_result_temp.dudp2 = sind_now.dic_p.dudp2;
				switch (params.order)
				{
				case First_order:
					calculation_icgn_pixel_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
						, jj, Cross_matrix, Num_weight, window_R
						, params.search_R, params.Min_corr, params.Min_error
						, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
					break;
				case Second_order:
					calculation_icgn_pixel2_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
						, jj, Cross_matrix, Num_weight, window_R
						, params.search_R, params.Min_corr, params.Min_error
						, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
					break;
				case D32_mixed:
					calculation_icgn_pixel2_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
						, jj, Cross_matrix, Num_weight, window_R
						, params.search_R, params.Min_corr, params.Min_error
						, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
					break;
				default:
					calculation_icgn_pixel_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
						, jj, Cross_matrix, Num_weight, window_R
						, params.search_R, params.Min_corr, params.Min_error
						, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
					break;
				}
				if (opt_dic_result_temp.NCC > params.Min_corr)
				{
					Result_Image->Cur_pixel = opt_dic_result_temp.Cur_pixel;
					Result_Image->Displace_pixel = opt_dic_result_temp.Displace_pixel;
					Result_Image->dudp1 = opt_dic_result_temp.dudp1;
					Result_Image->dvdp1 = opt_dic_result_temp.dvdp1;
					Result_Image->dudp2 = opt_dic_result_temp.dudp2;
					Result_Image->dvdp2 = opt_dic_result_temp.dvdp2;
					Result_Image->dudp3 = opt_dic_result_temp.dudp3;
					Result_Image->dvdp3 = opt_dic_result_temp.dvdp3;
					Result_Image->dudp4 = opt_dic_result_temp.dudp4;
					Result_Image->dvdp4 = opt_dic_result_temp.dvdp4;
					Result_Image->dudp5 = opt_dic_result_temp.dudp5;
					Result_Image->dvdp5 = opt_dic_result_temp.dvdp5;
					Result_Image->valid = true;
				}
				else if (sind_now.valid)
				{
					opt_dic_result_temp.Cur_pixel.x = pixel_x;
					opt_dic_result_temp.Cur_pixel.y = pixel_y;
					opt_dic_result_temp.Displace_pixel.x = pixel_x - ii;
					opt_dic_result_temp.Displace_pixel.y = pixel_y - jj;
					opt_dic_result_temp.dvdp1 = 0;
					opt_dic_result_temp.dvdp2 = 0;
					opt_dic_result_temp.dudp1 = 0;
					opt_dic_result_temp.dudp2 = 0;
					switch (params.order)
					{
					case First_order:
						calculation_icgn_pixel_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
							, jj, Cross_matrix, Num_weight, window_R
							, params.search_R, params.Min_corr, params.Min_error
							, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
						break;
					case Second_order:
						calculation_icgn_pixel2_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
							, jj, Cross_matrix, Num_weight, window_R
							, params.search_R, params.Min_corr, params.Min_error
							, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
						break;
					case D32_mixed:
						calculation_icgn_pixel2_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
							, jj, Cross_matrix, Num_weight, window_R
							, params.search_R, params.Min_corr, params.Min_error
							, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
						break;
					default:
						calculation_icgn_pixel_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
							, jj, Cross_matrix, Num_weight, window_R
							, params.search_R, params.Min_corr, params.Min_error
							, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
						break;
					}
					if (opt_dic_result_temp.NCC > params.Min_corr)
					{
						Result_Image->Cur_pixel = opt_dic_result_temp.Cur_pixel;
						Result_Image->Displace_pixel = opt_dic_result_temp.Displace_pixel;
						Result_Image->dudp1 = opt_dic_result_temp.dudp1;
						Result_Image->dvdp1 = opt_dic_result_temp.dvdp1;
						Result_Image->dudp2 = opt_dic_result_temp.dudp2;
						Result_Image->dvdp2 = opt_dic_result_temp.dvdp2;
						Result_Image->dudp3 = opt_dic_result_temp.dudp3;
						Result_Image->dvdp3 = opt_dic_result_temp.dvdp3;
						Result_Image->dudp4 = opt_dic_result_temp.dudp4;
						Result_Image->dvdp4 = opt_dic_result_temp.dvdp4;
						Result_Image->dudp5 = opt_dic_result_temp.dudp5;
						Result_Image->dvdp5 = opt_dic_result_temp.dvdp5;
						Result_Image->valid = true;
					}
				}

			}
		}
	}

	void DIC_algorithm::calculation_sind_pixel_3d_point(Image2D* Ref_Image, Image2D* Cur_Image, DIC_Result_2D_struct_point* Result_Image
		, Sind_struct_3d& sind_now, int view_number, const Eigen::MatrixXf& Cross_matrix, const int& Num_weight, const DIC_Params& params)
	{
		int ii = sind_now.pos.x;
		int jj = sind_now.pos.y;
		int ii_new = sind_now.pos_view[view_number].x;
		int jj_new = sind_now.pos_view[view_number].y;
		int window_R = params.radius;
		int search_R = params.search_R;
		int search_step = params.search_Step;
		float Min_corr = params.Min_corr; 
		int win_size = 2 * window_R + 1;
		Result_Image->valid = false;

		if ((Ref_Image->hess_mat.hess_valid() && Ref_Image->hess_mat.at_hess_valid(ii, jj) && Ref_Image->hess_mat.at_hess(ii, jj).valid)
			|| (Ref_Image->hess_mat.hess2_valid() && Ref_Image->hess_mat.at_hess2_valid(ii, jj) && Ref_Image->hess_mat.at_hess2(ii, jj).valid))
		{
			if (sind_now.Dis_map[view_number].cols() != Cross_matrix.rows() || sind_now.Dis_map[view_number].cols() != Cross_matrix.cols())
			{
				sind_now.Dis_map[view_number].resize(Cross_matrix.rows(), Cross_matrix.cols());
			}
			float mean_cc = sind_now.Update_map[view_number].array().mean();
			for (int pp = 0; pp < win_size; pp++)
			{
				for (int qq = 0; qq < win_size; qq++)
				{
					sind_now.Dis_map[view_number](pp, qq) =
						sind_now.Update_map[view_number](pp, qq) - mean_cc;
				}
			}
			int left_pixel = jj_new - search_R;
			int up_pixel = ii_new - search_R;
			int right_pixel = jj_new + search_R;
			int down_pixel = ii_new + search_R;
			left_pixel = left_pixel < window_R ? window_R : left_pixel;
			up_pixel = up_pixel < window_R ? window_R : up_pixel;
			right_pixel = right_pixel > (Ref_Image->eg_mat.cols() - 1 - window_R) ? (Ref_Image->eg_mat.cols() - 1 - window_R) : right_pixel;
			down_pixel = down_pixel > (Ref_Image->eg_mat.rows() - 1 - window_R) ? (Ref_Image->eg_mat.rows() - 1 - window_R) : down_pixel;

			int pixel_x = 0;
			int pixel_y = 0;
			float max_corr = 0;
			float sum_r = sind_now.Dis_map[view_number].array().square().sum(); 
			Eigen::MatrixXf cur_block;
			// 并行化外部循环
			for (int pp = left_pixel; pp <= right_pixel; pp += search_step)
			{
				for (int qq = up_pixel; qq <= down_pixel; qq += search_step)
				{
					float sum_mm = 0, sum_c = 0;

					cur_block = Cur_Image->eg_mat.block(qq - window_R, pp - window_R, win_size, win_size);
					float mean_val_temp = cur_block.mean();
					cur_block = cur_block.array() - mean_val_temp;
					sum_mm = (sind_now.Dis_map[view_number].array() * cur_block.array()).sum();
					sum_c = (cur_block.array().square()).sum();
					float corr_now = sum_mm / std::sqrt(sum_r * sum_c);

					if (corr_now > max_corr)
					{
						max_corr = corr_now;
						pixel_x = qq;
						pixel_y = pp;
					}
				}
			}


			if (max_corr > params.Min_error)
			{
				DIC_Result_2D_struct opt_dic_result_temp;
				opt_dic_result_temp.Cur_pixel.x = pixel_x;
				opt_dic_result_temp.Cur_pixel.y = pixel_y;
				opt_dic_result_temp.Displace_pixel.x = pixel_x - ii;
				opt_dic_result_temp.Displace_pixel.y = pixel_y - jj;

				opt_dic_result_temp.dvdp1 = sind_now.dicp[view_number].dvdp1;
				opt_dic_result_temp.dvdp2 = sind_now.dicp[view_number].dvdp2;
				opt_dic_result_temp.dudp1 = sind_now.dicp[view_number].dudp1;
				opt_dic_result_temp.dudp2 = sind_now.dicp[view_number].dudp2;
				switch (params.order)
				{
				case First_order:
					calculation_icgn_pixel_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
						, jj, Cross_matrix, Num_weight, window_R
						, params.search_R, params.Min_corr, params.Min_error
						, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
					break;
				case Second_order:
					calculation_icgn_pixel2_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
						, jj, Cross_matrix, Num_weight, window_R
						, params.search_R, params.Min_corr, params.Min_error
						, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
					break;
				case D32_mixed:
					calculation_icgn_pixel2_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
						, jj, Cross_matrix, Num_weight, window_R
						, params.search_R, params.Min_corr, params.Min_error
						, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
					break;
				default:
					calculation_icgn_pixel_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
						, jj, Cross_matrix, Num_weight, window_R
						, params.search_R, params.Min_corr, params.Min_error
						, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
					break;
				}
				if (opt_dic_result_temp.NCC > params.Min_corr)
				{
					Result_Image->Cur_pixel = opt_dic_result_temp.Cur_pixel;
					Result_Image->Displace_pixel = opt_dic_result_temp.Displace_pixel;
					Result_Image->dudp1 = opt_dic_result_temp.dudp1;
					Result_Image->dvdp1 = opt_dic_result_temp.dvdp1;
					Result_Image->dudp2 = opt_dic_result_temp.dudp2;
					Result_Image->dvdp2 = opt_dic_result_temp.dvdp2;
					Result_Image->dudp3 = opt_dic_result_temp.dudp3;
					Result_Image->dvdp3 = opt_dic_result_temp.dvdp3;
					Result_Image->dudp4 = opt_dic_result_temp.dudp4;
					Result_Image->dvdp4 = opt_dic_result_temp.dvdp4;
					Result_Image->dudp5 = opt_dic_result_temp.dudp5;
					Result_Image->dvdp5 = opt_dic_result_temp.dvdp5;
					Result_Image->valid = true;
				}
				else if (sind_now.valid)
				{
					opt_dic_result_temp.Cur_pixel.x = pixel_x;
					opt_dic_result_temp.Cur_pixel.y = pixel_y;
					opt_dic_result_temp.Displace_pixel.x = pixel_x - ii;
					opt_dic_result_temp.Displace_pixel.y = pixel_y - jj;
					opt_dic_result_temp.dvdp1 = 0;
					opt_dic_result_temp.dvdp2 = 0;
					opt_dic_result_temp.dudp1 = 0;
					opt_dic_result_temp.dudp2 = 0;
					switch (params.order)
					{
					case First_order:
						calculation_icgn_pixel_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
							, jj, Cross_matrix, Num_weight, window_R
							, params.search_R, params.Min_corr, params.Min_error
							, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
						break;
					case Second_order:
						calculation_icgn_pixel2_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
							, jj, Cross_matrix, Num_weight, window_R
							, params.search_R, params.Min_corr, params.Min_error
							, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
						break;
					case D32_mixed:
						calculation_icgn_pixel2_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
							, jj, Cross_matrix, Num_weight, window_R
							, params.search_R, params.Min_corr, params.Min_error
							, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
						break;
					default:
						calculation_icgn_pixel_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
							, jj, Cross_matrix, Num_weight, window_R
							, params.search_R, params.Min_corr, params.Min_error
							, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
						break;
					}
					if (opt_dic_result_temp.NCC > params.Min_corr)
					{
						Result_Image->Cur_pixel = opt_dic_result_temp.Cur_pixel;
						Result_Image->Displace_pixel = opt_dic_result_temp.Displace_pixel;
						Result_Image->dudp1 = opt_dic_result_temp.dudp1;
						Result_Image->dvdp1 = opt_dic_result_temp.dvdp1;
						Result_Image->dudp2 = opt_dic_result_temp.dudp2;
						Result_Image->dvdp2 = opt_dic_result_temp.dvdp2;
						Result_Image->dudp3 = opt_dic_result_temp.dudp3;
						Result_Image->dvdp3 = opt_dic_result_temp.dvdp3;
						Result_Image->dudp4 = opt_dic_result_temp.dudp4;
						Result_Image->dvdp4 = opt_dic_result_temp.dvdp4;
						Result_Image->dudp5 = opt_dic_result_temp.dudp5;
						Result_Image->dvdp5 = opt_dic_result_temp.dvdp5;
						Result_Image->valid = true;
					}
				}

			}
		}
	}
	void DIC_algorithm::calculation_initial_pixel_point(Image2D* Ref_Image, Image2D* Cur_Image, DIC_Result_2D_struct_point* Result_Image
		, int point_x, int point_y, Eigen::MatrixXf Cross_matrix, int Num_weight, DIC_Params params)
	{
		int ii = point_x;
		int jj = point_y;
		int ii_new = point_x;
		int jj_new = point_y;
		int window_R = params.radius;
		int search_R = params.search_R;
		int search_step = params.search_Step;
		float Min_corr = params.Min_corr;
		Result_Image->valid = false;


		if ((Ref_Image->hess_mat.hess_valid() && Ref_Image->hess_mat.at_hess_valid(ii, jj) && Ref_Image->hess_mat.at_hess(ii, jj).valid)
			|| (Ref_Image->hess_mat.hess2_valid() && Ref_Image->hess_mat.at_hess2_valid(ii, jj) && Ref_Image->hess_mat.at_hess2(ii, jj).valid))
		{
			Eigen::MatrixXf Dis_matrix = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
			if ((Ref_Image->hess_mat.hess_valid() && Ref_Image->hess_mat.at_hess_valid(ii, jj) && Ref_Image->hess_mat.at_hess(ii, jj).valid))
			{
				for (int pp = ii - window_R; pp <= ii + window_R; pp++)
				{
					for (int qq = jj - window_R; qq <= jj + window_R; qq++)
					{
						Dis_matrix(pp - ii + window_R, qq - jj + window_R) =
							Ref_Image->eg_mat(pp, qq) - Ref_Image->hess_mat.at_hess(ii, jj).mean_val;
					}
				}
			}
			else if ((Ref_Image->hess_mat.hess2_valid() && Ref_Image->hess_mat.at_hess2_valid(ii, jj) && Ref_Image->hess_mat.at_hess2(ii, jj).valid))
			{
				for (int pp = ii - window_R; pp <= ii + window_R; pp++)
				{
					for (int qq = jj - window_R; qq <= jj + window_R; qq++)
					{
						Dis_matrix(pp - ii + window_R, qq - jj + window_R) =
							Ref_Image->eg_mat(pp, qq) - Ref_Image->hess_mat.at_hess2(ii, jj).mean_val;
					}
				}
			}
			int left_pixel = jj_new - search_R;
			int up_pixel = ii_new - search_R;
			int right_pixel = jj_new + search_R;
			int down_pixel = ii_new + search_R;
			left_pixel = left_pixel < window_R ? window_R : left_pixel;
			up_pixel = up_pixel < window_R ? window_R : up_pixel;
			right_pixel = right_pixel > (Ref_Image->eg_mat.cols() - 1 - window_R) ? (Ref_Image->eg_mat.cols() - 1 - window_R) : right_pixel;
			down_pixel = down_pixel > (Ref_Image->eg_mat.rows() - 1 - window_R) ? (Ref_Image->eg_mat.rows() - 1 - window_R) : down_pixel;

			int pixel_x = 0;
			int pixel_y = 0;
			float corr_max = 0;
			float sum_r = Dis_matrix.array().square().sum();
#pragma omp parallel for collapse(2) shared(pixel_x, pixel_y) 
			for (int pp = left_pixel; pp <= right_pixel; pp += search_step)
			{
				for (int qq = up_pixel; qq <= down_pixel; qq += search_step)
				{
					float sum_mm = 0, sum_c = 0;
					float mean_val_temp = Cur_Image->get_mean_pixel(qq, pp);
					for (int tt = pp - window_R; tt <= pp + window_R; tt++)
					{
						for (int ss = qq - window_R; ss <= qq + window_R; ss++)
						{
							float sub_ref = Dis_matrix(ss - qq + window_R, tt - pp + window_R);
							float sub_cur = Cur_Image->eg_mat(ss, tt) - mean_val_temp;
							sum_mm += sub_ref * sub_cur;
							sum_c += sub_cur * sub_cur;
						}
					}
					float corr_now = sum_mm / sqrt(sum_r * sum_c);

#pragma omp critical
					if (corr_now > corr_max)
					{
						corr_max = corr_now;
						pixel_x = qq;
						pixel_y = pp;
					}
				}
			}

			if (corr_max > params.Min_error)
			{
				DIC_Result_2D_struct opt_dic_result_temp;
				opt_dic_result_temp.Cur_pixel.x = pixel_x;
				opt_dic_result_temp.Cur_pixel.y = pixel_y;
				opt_dic_result_temp.Displace_pixel.x = pixel_x - ii;
				opt_dic_result_temp.Displace_pixel.y = pixel_y - jj;
				opt_dic_result_temp.dvdp1 = 0;
				opt_dic_result_temp.dvdp2 = 0;
				opt_dic_result_temp.dudp1 = 0;
				opt_dic_result_temp.dudp2 = 0;
				switch (params.order)
				{
				case First_order:
					calculation_icgn_pixel_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
						, jj, Cross_matrix, Num_weight, window_R
						, params.search_R, params.Min_corr, params.Min_error
						, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
					break;
				case Second_order:
					calculation_icgn_pixel2_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
						, jj, Cross_matrix, Num_weight, window_R
						, params.search_R, params.Min_corr, params.Min_error
						, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
					break;
				case D32_mixed:
					calculation_icgn_pixel2_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
						, jj, Cross_matrix, Num_weight, window_R
						, params.search_R, params.Min_corr, params.Min_error
						, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
					break;
				default:
					calculation_icgn_pixel_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
						, jj, Cross_matrix, Num_weight, window_R
						, params.search_R, params.Min_corr, params.Min_error
						, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
					break;
				}
				if (opt_dic_result_temp.NCC > params.Min_corr)
				{
					Result_Image->Cur_pixel = opt_dic_result_temp.Cur_pixel;
					Result_Image->Displace_pixel = opt_dic_result_temp.Displace_pixel;
					Result_Image->dudp1 = opt_dic_result_temp.dudp1;
					Result_Image->dvdp1 = opt_dic_result_temp.dvdp1;
					Result_Image->dudp2 = opt_dic_result_temp.dudp2;
					Result_Image->dvdp2 = opt_dic_result_temp.dvdp2;
					Result_Image->dudp3 = opt_dic_result_temp.dudp3;
					Result_Image->dvdp3 = opt_dic_result_temp.dvdp3;
					Result_Image->dudp4 = opt_dic_result_temp.dudp4;
					Result_Image->dvdp4 = opt_dic_result_temp.dvdp4;
					Result_Image->dudp5 = opt_dic_result_temp.dudp5;
					Result_Image->dvdp5 = opt_dic_result_temp.dvdp5;
					Result_Image->valid = true;
				}
			}
		}
	}



	void DIC_algorithm::calculation_initial_pixel_view(Image2D* Ref_Image, Image2D* Cur_Image
		, const Camera_params& param_L, const Camera_params& param_R
		, const Eigen::MatrixXf& Proj, const float& angle_Z, Image2D_Result* Result_Image
		, Sind_struct_3d& sind_now, int view_number, const Eigen::MatrixXf& Cross_matrix, const int& Num_weight, const DIC_Params& params)
	{
		if(params.enhance_search)
		{
			auto pixel_ini_undis = Gen_Undistort_pixel(Point_2D_struct(sind_now.pos.y, sind_now.pos.x), param_L);
			int ii = sind_now.pos.x;
			int jj = sind_now.pos.y;
			Result_Image->at_result(ii, jj).valid = false;
			Result_Image->at_result(ii, jj).valid_first = false;
			DIC_Result_2D_struct opt_dic_result;
			opt_dic_result.NCC = 0;
			int window_R = params.radius;
			int Search_R = params.search_R_Epipolar;
			int search_step = params.search_Step;
			search_step = search_step < 1 ? 1 : search_step;
			if ((Ref_Image->hess_mat.hess_valid() && Ref_Image->hess_mat.at_hess_valid(ii, jj) && Ref_Image->hess_mat.at_hess(ii, jj).valid)
				|| (Ref_Image->hess_mat.hess2_valid() && Ref_Image->hess_mat.at_hess2_valid(ii, jj) && Ref_Image->hess_mat.at_hess2(ii, jj).valid))
			{
				if (sind_now.Dis_map[view_number].cols() != Cross_matrix.rows() || sind_now.Dis_map[view_number].cols() != Cross_matrix.cols())
				{
					sind_now.Dis_map[view_number].resize(Cross_matrix.rows(), Cross_matrix.cols());
				}
				float mean_cc = sind_now.Ref_map[view_number].array().mean();
				for (int pp = 0; pp < window_R * 2 + 1; pp++)
				{
					for (int qq = 0; qq < window_R * 2 + 1; qq++)
					{
						sind_now.Dis_map[view_number](pp, qq) =
							sind_now.Ref_map[view_number](pp, qq) - mean_cc;
					}
				}


				float corr_max = 0;
				int pixel_x = 0;
				int pixel_y = 0;

				float a_ini = Proj(0, 0) * pixel_ini_undis.x + Proj(0, 1) * pixel_ini_undis.y + Proj(0, 2);
				float b_ini = Proj(1, 0) * pixel_ini_undis.x + Proj(1, 1) * pixel_ini_undis.y + Proj(1, 2);
				float c_ini = Proj(2, 0) * pixel_ini_undis.x + Proj(2, 1) * pixel_ini_undis.y + Proj(2, 2);

				float nu_ini = a_ini * a_ini + b_ini * b_ini;
				nu_ini = nu_ini ? 1. / sqrt(nu_ini) : 1;

				Eigen::MatrixXi tran_X_matrix = Eigen::MatrixXi::Zero(window_R * 2 + 1, window_R * 2 + 1);
				Eigen::MatrixXi tran_Y_matrix = Eigen::MatrixXi::Zero(window_R * 2 + 1, window_R * 2 + 1);
				for (int pp = -window_R; pp <= +window_R; pp++)
				{
					int pps = pp + window_R;
					float delta_x = pp;
					for (int qq = -window_R; qq <= +window_R; qq++)
					{
						int qqs = qq + window_R;
						float delta_y = qq;
						float tran_x = delta_x * cos(angle_Z) + delta_y * sin(angle_Z);
						float tran_y = -delta_x * sin(angle_Z) + delta_y * cos(angle_Z);
						int tran_x_floor = round(tran_x);
						int tran_y_floor = round(tran_y);
						tran_X_matrix(pps, qqs) = tran_x_floor;
						tran_Y_matrix(pps, qqs) = tran_y_floor;
					}
				}
				if (fabs(a_ini / b_ini) < fabs(b_ini / a_ini))
				{
					float ratio_x = (float)jj / (float)Cur_Image->eg_mat.cols() - 0.5;
					float ratio_y = (float)ii / (float)Cur_Image->eg_mat.rows() - 0.5;
					float ratio_y_new = ratio_x * cos(angle_Z) + ratio_y * sin(angle_Z) + 0.5;
					float ratio_x_new = -ratio_x * sin(angle_Z) + ratio_y * cos(angle_Z) + 0.5;
					int pixel_begin = Cur_Image->eg_mat.cols() * ratio_y_new - Cur_Image->eg_mat.cols() / 100.0 * (float)params.search_R_Distance;
					int pixel_end = Cur_Image->eg_mat.cols() * ratio_y_new + Cur_Image->eg_mat.cols() / 100.0 * (float)params.search_R_Distance;
					pixel_begin = pixel_begin < window_R ? window_R : pixel_begin;
					pixel_end = pixel_end > (Cur_Image->eg_mat.cols() - window_R) ? (Cur_Image->eg_mat.cols() - window_R) : pixel_end;
					for (int search_p = 0; search_p < (Search_R * 2 + 1); search_p++)
					{
						float search_p_now;
						if (search_p % 2 == 0)
						{
							search_p_now = -(search_p + 1) / 2;
						}
						else
						{
							search_p_now = (search_p + 1) / 2;
						}

						float a = a_ini + Proj(0, 1) * search_p_now * 3;
						float b = b_ini + Proj(1, 1) * search_p_now * 3;
						float c = c_ini + Proj(2, 1) * search_p_now * 3;
						float nu = a * a + b * b;
						nu = nu ? 1. / sqrt(nu) : 1.;
						a *= nu; b *= nu; c *= nu;

#pragma omp parallel shared(opt_dic_result) 
						for (int qq = pixel_begin; qq < pixel_end; qq = qq + search_step)
						{
							if (Result_Image->need_stop)
							{
								continue;
							}
							int pp = (-c - a * qq) / b;

							auto pixel_ref = Gen_distort_pixel(Point_2D_struct(qq, pp), param_R);
							int pp_new = pixel_ref.y;
							int qq_new = pixel_ref.x;
							//if (search_p == 0)
							//{
							//	std::cout << pp_new << "\t" << qq_new << std::endl;
							//}
							if (!(pp_new < window_R || pp_new >= (Cur_Image->eg_mat.rows() - window_R))
								&& !(qq_new < window_R || qq_new >= (Cur_Image->eg_mat.cols() - window_R)))
							{
								float mean_val_temp = Cur_Image->get_mean_pixel(pp_new, qq_new);
								float sum_mm = 0, sum_c = 0, sum_r = 0;
								bool success = true;
								// 内部循环不能并行化，因为它们依赖于外部循环的结果
								for (int tt = 0; tt < 2 * window_R + 1; tt++)
								{
									if (!success)
									{
										break;
									}
									for (int ss = 0; ss < 2 * window_R + 1; ss++)
									{
										int tran_x_floor = pp_new + tran_X_matrix(tt, ss);
										int tran_y_floor = qq_new + tran_Y_matrix(tt, ss);

										// 检查变换后的坐标是否有效
										if (tran_x_floor < 0 || tran_y_floor < 0 ||
											tran_x_floor >= Cur_Image->eg_mat.rows() || tran_y_floor >= Cur_Image->eg_mat.cols())
										{
											success = false;
											break;
										}

										float sub_ref = sind_now.Dis_map[view_number](tt, ss);
										float sub_cur = Cur_Image->eg_mat(tran_x_floor, tran_y_floor) - mean_val_temp;

										sum_mm += sub_ref * sub_cur;
										sum_r += sub_ref * sub_ref;
										sum_c += sub_cur * sub_cur;
									}
								}
								float corr_now = sum_mm / sqrt(sum_r * sum_c);

								// 使用临界区来保证对共享变量的安全访问
								// && corr_now > 0
								if (success)
								{
									DIC_Result_2D_struct opt_dic_result_temp;
									opt_dic_result_temp.Displace_pixel.x = pp_new - ii;
									opt_dic_result_temp.Displace_pixel.y = qq_new - jj;
									opt_dic_result_temp.dvdp1 = cos(angle_Z) - 1;
									opt_dic_result_temp.dvdp2 = sin(angle_Z);
									opt_dic_result_temp.dudp1 = -sin(angle_Z);
									opt_dic_result_temp.dudp2 = cos(angle_Z) - 1;
									switch (params.order)
									{

									case First_order:
										calculation_icgn_pixel_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
											, jj, Cross_matrix, Num_weight, window_R
											, params.search_R, params.Min_corr, params.Min_error
											, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
										break;
									case Second_order:
										calculation_icgn_pixel2_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
											, jj, Cross_matrix, Num_weight, window_R
											, params.search_R, params.Min_corr, params.Min_error
											, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
										break;
									case D32_mixed:
										calculation_icgn_pixel2_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
											, jj, Cross_matrix, Num_weight, window_R
											, params.search_R, params.Min_corr, params.Min_error
											, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
										break;
									default:
										calculation_icgn_pixel_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
											, jj, Cross_matrix, Num_weight, window_R
											, params.search_R, params.Min_corr, params.Min_error
											, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
										break;
									}
									if (opt_dic_result_temp.NCC > opt_dic_result.NCC)
									{
#pragma omp critical
										{
											if (opt_dic_result_temp.NCC > opt_dic_result.NCC)
											{
												opt_dic_result = opt_dic_result_temp;
											}
										}
									}
								}
							}
						}
					}
				}
				else
				{
					float ratio_x = (float)jj / (float)Cur_Image->eg_mat.cols() - 0.5;
					float ratio_y = (float)ii / (float)Cur_Image->eg_mat.rows() - 0.5;
					float ratio_y_new = ratio_x * cos(angle_Z) + ratio_y * sin(angle_Z) + 0.5;
					float ratio_x_new = -ratio_x * sin(angle_Z) + ratio_y * cos(angle_Z) + 0.5;
					int pixel_begin = Cur_Image->eg_mat.rows() * ratio_x_new - Cur_Image->eg_mat.rows() / 100.0 * (float)params.search_R_Distance;
					int pixel_end = Cur_Image->eg_mat.rows() * ratio_x_new + Cur_Image->eg_mat.rows() / 100.0 * (float)params.search_R_Distance;
					pixel_begin = pixel_begin < window_R ? window_R : pixel_begin;
					pixel_end = pixel_end > (Cur_Image->eg_mat.rows() - window_R) ? (Cur_Image->eg_mat.rows() - window_R) : pixel_end;
					for (int search_p = 0; search_p < (Search_R * 2 + 1); search_p++)
					{
						float search_p_now;
						if (search_p % 2 == 0)
						{
							search_p_now = -(search_p + 1) / 2;
						}
						else
						{
							search_p_now = (search_p + 1) / 2;
						}

						float a = a_ini + Proj(0, 0) * search_p_now * 3;
						float b = b_ini + Proj(1, 0) * search_p_now * 3;
						float c = c_ini + Proj(2, 0) * search_p_now * 3;
						float nu = a * a + b * b;
						nu = nu ? 1. / sqrt(nu) : 1.;
						a *= nu; b *= nu; c *= nu;
//#pragma omp parallel shared(opt_dic_result) 
						for (int pp = pixel_begin; pp < pixel_end; pp = pp + search_step)
						{
							if (Result_Image->need_stop)
							{
								continue;
							}
							int qq = -(b * pp + c) / a;
							auto pixel_ref = Gen_distort_pixel(Point_2D_struct(qq, pp), param_R);
							int pp_new = pixel_ref.y;
							int qq_new = pixel_ref.x;
							if (!(pp_new < window_R || pp_new >= (Cur_Image->eg_mat.rows() - window_R))
								&& !(qq_new < window_R || qq_new >= (Cur_Image->eg_mat.cols() - window_R)))
							{
								float mean_val_temp = Cur_Image->get_mean_pixel(pp_new, qq_new);
								float sum_mm = 0, sum_c = 0, sum_r = 0;
								bool success = true;
								// 内部循环不能并行化，因为它们依赖于外部循环的结果
								for (int tt = 0; tt < 2 * window_R + 1; tt++)
								{
									if (!success)
									{
										break;
									}
									for (int ss = 0; ss < 2 * window_R + 1; ss++)
									{
										int tran_x_floor = pp_new + tran_X_matrix(tt, ss);
										int tran_y_floor = qq_new + tran_Y_matrix(tt, ss);

										// 检查变换后的坐标是否有效
										if (tran_x_floor < 0 || tran_y_floor < 0 ||
											tran_x_floor >= Cur_Image->eg_mat.rows() || tran_y_floor >= Cur_Image->eg_mat.cols())
										{
											success = false;
											break;
										}

										float sub_ref = sind_now.Dis_map[view_number](tt, ss);

										float sub_cur = Cur_Image->eg_mat(tran_x_floor, tran_y_floor) - mean_val_temp;
										sum_mm += sub_ref * sub_cur;
										sum_r += sub_ref * sub_ref;
										sum_c += sub_cur * sub_cur;
									}
								}

								float corr_now = sum_mm / sqrt(sum_r * sum_c);
								// 使用临界区来保证对共享变量的安全访问
								if (success && corr_now > 0)
								{
									DIC_Result_2D_struct opt_dic_result_temp;
									opt_dic_result_temp.Displace_pixel.x = pp_new - ii;
									opt_dic_result_temp.Displace_pixel.y = qq_new - jj;
									opt_dic_result_temp.dvdp1 = cos(angle_Z) - 1;
									opt_dic_result_temp.dvdp2 = sin(angle_Z);
									opt_dic_result_temp.dudp1 = -sin(angle_Z);
									opt_dic_result_temp.dudp2 = cos(angle_Z) - 1;
									switch (params.order)
									{
									case First_order:
										calculation_icgn_pixel_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
											, jj, Cross_matrix, Num_weight, window_R
											, params.search_R, params.Min_corr, params.Min_error
											, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
										break;
									case Second_order:
										calculation_icgn_pixel2_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
											, jj, Cross_matrix, Num_weight, window_R
											, params.search_R, params.Min_corr, params.Min_error
											, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
										break;
									case D32_mixed:
										calculation_icgn_pixel2_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
											, jj, Cross_matrix, Num_weight, window_R
											, params.search_R, params.Min_corr, params.Min_error
											, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
										break;
									default:
										calculation_icgn_pixel_guess(Ref_Image, Cur_Image, &opt_dic_result_temp, ii
											, jj, Cross_matrix, Num_weight, window_R
											, params.search_R, params.Min_corr, params.Min_error
											, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
										break;
									}
									if (opt_dic_result_temp.NCC > opt_dic_result.NCC)
									{
//#pragma omp critical
										{
											if (opt_dic_result_temp.NCC > opt_dic_result.NCC)
											{
												opt_dic_result = opt_dic_result_temp;
											}
										}
									}
								}
							}
						}
					}

				}
				if (opt_dic_result.NCC > params.Min_corr)
				{
					Result_Image->at_result(ii, jj) = opt_dic_result;
				}
			}
		}
		else
		{
			auto pixel_ini_undis = Gen_Undistort_pixel(Point_2D_struct(sind_now.pos.y, sind_now.pos.x), param_L);
			int ii = sind_now.pos.x;
			int jj = sind_now.pos.y;
			Result_Image->at_result(ii, jj).valid = false;
			Result_Image->at_result(ii, jj).valid_first = false;
			DIC_Result_2D_struct opt_dic_result;
			opt_dic_result.NCC = 0;
			int window_R = params.radius;
			int Search_R = params.search_R_Epipolar;
			int search_step = params.search_Step;
			search_step = search_step < 1 ? 1 : search_step;
			if ((Ref_Image->hess_mat.hess_valid() && Ref_Image->hess_mat.at_hess_valid(ii, jj) && Ref_Image->hess_mat.at_hess(ii, jj).valid)
				|| (Ref_Image->hess_mat.hess2_valid() && Ref_Image->hess_mat.at_hess2_valid(ii, jj) && Ref_Image->hess_mat.at_hess2(ii, jj).valid))
			{
				if (sind_now.Dis_map[view_number].cols() != Cross_matrix.rows() || sind_now.Dis_map[view_number].cols() != Cross_matrix.cols())
				{
					sind_now.Dis_map[view_number].resize(Cross_matrix.rows(), Cross_matrix.cols());
				}
				float mean_cc = sind_now.Ref_map[view_number].array().mean();
				for (int pp = 0; pp < window_R * 2 + 1; pp++)
				{
					for (int qq = 0; qq < window_R * 2 + 1; qq++)
					{
						sind_now.Dis_map[view_number](pp, qq) =
							sind_now.Ref_map[view_number](pp, qq) - mean_cc;
					}
				}


				float corr_max = -1;
				int pixel_x = 0;
				int pixel_y = 0;

				float a_ini = Proj(0, 0) * pixel_ini_undis.x + Proj(0, 1) * pixel_ini_undis.y + Proj(0, 2);
				float b_ini = Proj(1, 0) * pixel_ini_undis.x + Proj(1, 1) * pixel_ini_undis.y + Proj(1, 2);
				float c_ini = Proj(2, 0) * pixel_ini_undis.x + Proj(2, 1) * pixel_ini_undis.y + Proj(2, 2);

				float nu_ini = a_ini * a_ini + b_ini * b_ini;
				nu_ini = nu_ini ? 1. / sqrt(nu_ini) : 1;

				Eigen::MatrixXi tran_X_matrix = Eigen::MatrixXi::Zero(window_R * 2 + 1, window_R * 2 + 1);
				Eigen::MatrixXi tran_Y_matrix = Eigen::MatrixXi::Zero(window_R * 2 + 1, window_R * 2 + 1);
				for (int pp = -window_R; pp <= +window_R; pp++)
				{
					int pps = pp + window_R;
					float delta_x = pp;
					for (int qq = -window_R; qq <= +window_R; qq++)
					{
						int qqs = qq + window_R;
						float delta_y = qq;
						float tran_x = delta_x * cos(angle_Z) + delta_y * sin(angle_Z);
						float tran_y = -delta_x * sin(angle_Z) + delta_y * cos(angle_Z);
						int tran_x_floor = round(tran_x);
						int tran_y_floor = round(tran_y);
						tran_X_matrix(pps, qqs) = tran_x_floor;
						tran_Y_matrix(pps, qqs) = tran_y_floor;
					}
				}
				if (fabs(a_ini / b_ini) < fabs(b_ini / a_ini))
				{
					float ratio_x = (float)jj / (float)Cur_Image->eg_mat.cols() - 0.5;
					float ratio_y = (float)ii / (float)Cur_Image->eg_mat.rows() - 0.5;
					float ratio_y_new = ratio_x * cos(angle_Z) + ratio_y * sin(angle_Z) + 0.5;
					float ratio_x_new = -ratio_x * sin(angle_Z) + ratio_y * cos(angle_Z) + 0.5;
					int pixel_begin = Cur_Image->eg_mat.cols() * ratio_y_new - Cur_Image->eg_mat.cols() / 100.0 * (float)params.search_R_Distance;
					int pixel_end = Cur_Image->eg_mat.cols() * ratio_y_new + Cur_Image->eg_mat.cols() / 100.0 * (float)params.search_R_Distance;
					pixel_begin = pixel_begin < window_R ? window_R : pixel_begin;
					pixel_end = pixel_end > (Cur_Image->eg_mat.cols() - window_R) ? (Cur_Image->eg_mat.cols() - window_R) : pixel_end;
					for (int search_p = 0; search_p < (Search_R * 2 + 1); search_p++)
					{
						float search_p_now;
						if (search_p % 2 == 0)
						{
							search_p_now = -(search_p + 1) / 2;
						}
						else
						{
							search_p_now = (search_p + 1) / 2;
						}

						float a = a_ini + Proj(0, 1) * search_p_now * 3;
						float b = b_ini + Proj(1, 1) * search_p_now * 3;
						float c = c_ini + Proj(2, 1) * search_p_now * 3;
						float nu = a * a + b * b;
						nu = nu ? 1. / sqrt(nu) : 1.;
						a *= nu; b *= nu; c *= nu;
#pragma omp parallel shared(corr_max, pixel_x, pixel_y)
						for (int qq = pixel_begin; qq < pixel_end; qq = qq + search_step)
						{
							if (Result_Image->need_stop)
							{
								continue;
							}
							int pp = (-c - a * qq) / b;
							auto pixel_ref = Gen_distort_pixel(Point_2D_struct(qq, pp), param_R);
							int pp_new = pixel_ref.y;
							int qq_new = pixel_ref.x;
							if (!(pp_new < window_R || pp_new >= (Cur_Image->eg_mat.rows() - window_R))
								&& !(qq_new < window_R || qq_new >= (Cur_Image->eg_mat.cols() - window_R)))
							{
								float mean_val_temp = Cur_Image->get_mean_pixel(pp_new, qq_new);
								float sum_mm = 0, sum_c = 0, sum_r = 0;
								bool success = true;
								for (int tt = 0; tt < 2 * window_R + 1; tt++)
								{
									if (!success)
									{
										break;
									}
									for (int ss = 0; ss < 2 * window_R + 1; ss++)
									{
										int tran_x_floor = pp_new + tran_X_matrix(tt, ss);
										int tran_y_floor = qq_new + tran_Y_matrix(tt, ss);

										if (tran_x_floor < 0 || tran_y_floor < 0 ||
											tran_x_floor >= Cur_Image->eg_mat.rows() || tran_y_floor >= Cur_Image->eg_mat.cols())
										{
											success = false;
											break;
										}

										float sub_ref = sind_now.Dis_map[view_number](tt, ss);
										float sub_cur = Cur_Image->eg_mat(tran_x_floor, tran_y_floor) - mean_val_temp;

										sum_mm += sub_ref * sub_cur;
										sum_r += sub_ref * sub_ref;
										sum_c += sub_cur * sub_cur;
									}
								}
								float corr_now = sum_mm / sqrt(sum_r * sum_c);
								if (corr_now > corr_max)
								{
#pragma omp critical
									{
										if (corr_now > corr_max)
										{
											corr_max = corr_now;
											pixel_x = pp_new;
											pixel_y = qq_new;
										}
									}
								}
							}
						}
					}

					if (corr_max > params.Min_error)
					{
						opt_dic_result.Displace_pixel.x = pixel_x - ii;
						opt_dic_result.Displace_pixel.y = pixel_y - jj;
						opt_dic_result.dvdp1 = cos(angle_Z) - 1;
						opt_dic_result.dvdp2 = sin(angle_Z);
						opt_dic_result.dudp1 = -sin(angle_Z);
						opt_dic_result.dudp2 = cos(angle_Z) - 1;
						switch (params.order)
						{

						case First_order:
							calculation_icgn_pixel_guess(Ref_Image, Cur_Image, &opt_dic_result, ii
								, jj, Cross_matrix, Num_weight, window_R
								, params.search_R, params.Min_corr, params.Min_error
								, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
							break;
						case Second_order:
							calculation_icgn_pixel2_guess(Ref_Image, Cur_Image, &opt_dic_result, ii
								, jj, Cross_matrix, Num_weight, window_R
								, params.search_R, params.Min_corr, params.Min_error
								, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
							break;
						case D32_mixed:
							calculation_icgn_pixel2_guess(Ref_Image, Cur_Image, &opt_dic_result, ii
								, jj, Cross_matrix, Num_weight, window_R
								, params.search_R, params.Min_corr, params.Min_error
								, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
							break;
						default:
							calculation_icgn_pixel_guess(Ref_Image, Cur_Image, &opt_dic_result, ii
								, jj, Cross_matrix, Num_weight, window_R
								, params.search_R, params.Min_corr, params.Min_error
								, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
							break;
						}
					}
				}
				else
				{
					float ratio_x = (float)jj / (float)Cur_Image->eg_mat.cols() - 0.5;
					float ratio_y = (float)ii / (float)Cur_Image->eg_mat.rows() - 0.5;
					float ratio_y_new = ratio_x * cos(angle_Z) + ratio_y * sin(angle_Z) + 0.5;
					float ratio_x_new = -ratio_x * sin(angle_Z) + ratio_y * cos(angle_Z) + 0.5;
					int pixel_begin = Cur_Image->eg_mat.rows() * ratio_x_new - Cur_Image->eg_mat.rows() / 100.0 * (float)params.search_R_Distance;
					int pixel_end = Cur_Image->eg_mat.rows() * ratio_x_new + Cur_Image->eg_mat.rows() / 100.0 * (float)params.search_R_Distance;
					pixel_begin = pixel_begin < window_R ? window_R : pixel_begin;
					pixel_end = pixel_end > (Cur_Image->eg_mat.rows() - window_R) ? (Cur_Image->eg_mat.rows() - window_R) : pixel_end;
					for (int search_p = 0; search_p < (Search_R * 2 + 1); search_p++)
					{
						float search_p_now;
						if (search_p % 2 == 0)
						{
							search_p_now = -(search_p + 1) / 2;
						}
						else
						{
							search_p_now = (search_p + 1) / 2;
						}

						float a = a_ini + Proj(0, 0) * search_p_now * 3;
						float b = b_ini + Proj(1, 0) * search_p_now * 3;
						float c = c_ini + Proj(2, 0) * search_p_now * 3;
						float nu = a * a + b * b;
						nu = nu ? 1. / sqrt(nu) : 1.;
						a *= nu; b *= nu; c *= nu;
#pragma omp parallel shared(corr_max, pixel_x, pixel_y)
						for (int pp = pixel_begin; pp < pixel_end; pp = pp + search_step)
						{
							if (Result_Image->need_stop)
							{
								continue;
							}
							int qq = -(b * pp + c) / a;
							auto pixel_ref = Gen_distort_pixel(Point_2D_struct(qq, pp), param_R);
							int pp_new = pixel_ref.y;
							int qq_new = pixel_ref.x;
							if (!(pp_new < window_R || pp_new >= (Cur_Image->eg_mat.rows() - window_R))
								&& !(qq_new < window_R || qq_new >= (Cur_Image->eg_mat.cols() - window_R)))
							{
								float mean_val_temp = Cur_Image->get_mean_pixel(pp_new, qq_new);
								float sum_mm = 0, sum_c = 0, sum_r = 0;
								bool success = true;
								// 内部循环不能并行化，因为它们依赖于外部循环的结果
								for (int tt = 0; tt < 2 * window_R + 1; tt++)
								{
									if (!success)
									{
										break;
									}
									for (int ss = 0; ss < 2 * window_R + 1; ss++)
									{
										int tran_x_floor = pp_new + tran_X_matrix(tt, ss);
										int tran_y_floor = qq_new + tran_Y_matrix(tt, ss);

										// 检查变换后的坐标是否有效
										if (tran_x_floor < 0 || tran_y_floor < 0 ||
											tran_x_floor >= Cur_Image->eg_mat.rows() || tran_y_floor >= Cur_Image->eg_mat.cols())
										{
											success = false;
											break;
										}

										float sub_ref = sind_now.Dis_map[view_number](tt, ss);

										float sub_cur = Cur_Image->eg_mat(tran_x_floor, tran_y_floor) - mean_val_temp;
										sum_mm += sub_ref * sub_cur;
										sum_r += sub_ref * sub_ref;
										sum_c += sub_cur * sub_cur;
									}
								}
								float corr_now = sum_mm / sqrt(sum_r * sum_c);
								if (corr_now > corr_max)
								{
#pragma omp critical
									{
										if (corr_now > corr_max)
										{
											corr_max = corr_now;
											pixel_x = pp_new;
											pixel_y = qq_new;
										}
									}
								}
							}
						}
					}

					if (corr_max > params.Min_error)
					{
						opt_dic_result.Displace_pixel.x = pixel_x - ii;
						opt_dic_result.Displace_pixel.y = pixel_y - jj;
						opt_dic_result.dvdp1 = cos(angle_Z) - 1;
						opt_dic_result.dvdp2 = sin(angle_Z);
						opt_dic_result.dudp1 = -sin(angle_Z);
						opt_dic_result.dudp2 = cos(angle_Z) - 1;
						switch (params.order)
						{

						case First_order:
							calculation_icgn_pixel_guess(Ref_Image, Cur_Image, &opt_dic_result, ii
								, jj, Cross_matrix, Num_weight, window_R
								, params.search_R, params.Min_corr, params.Min_error
								, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
							break;
						case Second_order:
							calculation_icgn_pixel2_guess(Ref_Image, Cur_Image, &opt_dic_result, ii
								, jj, Cross_matrix, Num_weight, window_R
								, params.search_R, params.Min_corr, params.Min_error
								, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
							break;
						case D32_mixed:
							calculation_icgn_pixel2_guess(Ref_Image, Cur_Image, &opt_dic_result, ii
								, jj, Cross_matrix, Num_weight, window_R
								, params.search_R, params.Min_corr, params.Min_error
								, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
							break;
						default:
							calculation_icgn_pixel_guess(Ref_Image, Cur_Image, &opt_dic_result, ii
								, jj, Cross_matrix, Num_weight, window_R
								, params.search_R, params.Min_corr, params.Min_error
								, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
							break;
						}
					}

				}
				if (opt_dic_result.NCC > params.Min_corr)
				{
					Result_Image->at_result(ii, jj) = opt_dic_result;
				}
			}
		}
	}



	void DIC_algorithm::calculation_icgn_sind(
		Image2D* Ref_Image, Image2D* Cur_Image, Image2D_Result* Result_Image,
		std::vector<Pixel_2D_struct> Sind, Eigen::MatrixXf Cross_matrix, int Num_weight,
		int window_R, int Step, int search_R, float Min_corr, float Min_error, float stop_g,
		int max_iter, Window_Cross_type cross, Interpolation_method interp)
	{
		// 初始化参数
		if (Sind.size() == 0)
		{
			return;
		}
		int rows = Ref_Image->eg_mat.rows();
		int cols = Ref_Image->eg_mat.cols();
		std::vector<std::vector<bool>> visited(rows, std::vector<bool>(cols, false));
		std::queue<Task> taskQueue;
		std::mutex queueMutex;  // 保护任务队列和 visited
		std::condition_variable cv;  // 用于通知任务队列的变化
		std::atomic<bool> done(false);  // 标识任务是否完成
		std::atomic<int> activeThreads(0);  // 当前活动线程数
		// 将初始种子点加入任务队列
		{
			std::lock_guard<std::mutex> lock(queueMutex);
			for (const auto& seed : Sind) {
				taskQueue.push({ seed, seed });  // 初始任务的父像素为自身
				visited[seed.x][seed.y] = true;
			}
		}
		int numThreads;
		if (std::thread::hardware_concurrency() == 0)
		{
			numThreads = 8;
		}
		else
		{
			numThreads = std::thread::hardware_concurrency() - Thread_for_show;
			numThreads = numThreads <= 0 ? 1 : numThreads;
		}
		std::vector<std::thread> workers;
		// 工作线程函数
		auto workerFunc = [&]() {
			Eigen::MatrixXf New_cur_matrix = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
			Eigen::MatrixXf Diff_std = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
			Eigen::MatrixXf Def_du = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
			Eigen::MatrixXf Def_dv = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
			Eigen::MatrixXf Def_dup1 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
			Eigen::MatrixXf Def_dup2 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
			Eigen::MatrixXf Def_dvp1 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
			Eigen::MatrixXf Def_dvp2 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
			Eigen::MatrixXf norm_diff_matrix = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
			Eigen::MatrixXf sub_diff_matrix = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
			Eigen::MatrixXf delta_x_matrix = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
			Eigen::MatrixXf delta_y_matrix = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
			for (int pp = (-window_R); pp < (+window_R + 1); pp++)
			{
				int index_x = pp + window_R;
				for (int qq = (-window_R); qq < (+window_R + 1); qq++)
				{
					int index_y = qq + window_R;
					//if (Cross_matrix(index_x, index_y))
					{
						delta_x_matrix(index_x, index_y) = pp;
						delta_y_matrix(index_x, index_y) = qq;
					}
				}
			}
			while (true) {
				Task task;
				{
					std::unique_lock<std::mutex> lock(queueMutex);
					// 等待任务队列非空或任务完成
					cv.wait(lock, [&]() { return !taskQueue.empty() || done.load(); });
					if (done.load() && taskQueue.empty()) {
						break; // 任务完成，退出
					}
					// 取出任务
					task = taskQueue.front();
					taskQueue.pop();
					activeThreads++;
				}
				// 处理任务
				Pixel_2D_struct current = task.current;
				Pixel_2D_struct parent = task.parent;
				if (Result_Image->need_stop)
				{
					return;
				}
				if (Result_Image->at_result_valid(current.x, current.y))
				{
					if (!Result_Image->at_result(current.x, current.y).valid)
					{
						// 计算位移基于父像素
						float delta_x_neighbor = static_cast<float>(current.x - parent.x);
						float delta_y_neighbor = static_cast<float>(current.y - parent.y);
						auto& result_temp = Result_Image->at_result(parent.x, parent.y);
						auto& result_curr = Result_Image->at_result(current.x, current.y);
						result_curr.Displace_pixel.x =
							result_temp.Displace_pixel.x
							+ result_temp.dvdp1 * delta_x_neighbor
							+ result_temp.dvdp2 * delta_y_neighbor;
						result_curr.Displace_pixel.y =
							result_temp.Displace_pixel.y
							+ result_temp.dudp1 * delta_x_neighbor
							+ result_temp.dudp2 * delta_y_neighbor;
						result_curr.dudp1 = result_temp.dudp1;
						result_curr.dudp2 = result_temp.dudp2;
						result_curr.dvdp1 = result_temp.dvdp1;
						result_curr.dvdp2 = result_temp.dvdp2;
						result_curr.valid = false;
						result_curr.valid_first = true;
						calculation_icgn_pixel(Ref_Image, Cur_Image, Result_Image, current.x, current.y,
							Cross_matrix, Num_weight, window_R, search_R, Min_corr, Min_error
							, New_cur_matrix, Diff_std, Def_du, Def_dv, Def_dup1, Def_dup2, Def_dvp1, Def_dvp2, norm_diff_matrix, sub_diff_matrix, delta_x_matrix, delta_y_matrix
							, false, stop_g, max_iter, cross, interp);
						if ((!result_curr.valid
							&& Result_Image->at_result_before_valid(current.x, current.y) != false
							&& Result_Image->at_result_befero(current.x, current.y).valid))
						{
							calculation_icgn_pixel(Ref_Image, Cur_Image, Result_Image, current.x, current.y,
								Cross_matrix, Num_weight, window_R, search_R, Min_corr, Min_error
								, New_cur_matrix, Diff_std, Def_du, Def_dv, Def_dup1, Def_dup2, Def_dvp1, Def_dvp2, norm_diff_matrix, sub_diff_matrix, delta_x_matrix, delta_y_matrix
								, true, stop_g, max_iter, cross, interp);
						}
					}
					if (Result_Image->at_result(current.x, current.y).valid)
					{
						std::vector<Pixel_2D_struct> neighbors = {
							Pixel_2D_struct{current.x - Step, current.y},
							Pixel_2D_struct{current.x + Step, current.y},
							Pixel_2D_struct{current.x, current.y - Step},
							Pixel_2D_struct{current.x, current.y + Step}
						};
						{
							std::lock_guard<std::mutex> lock(queueMutex);
							Result_Image->valid_points++;
							for (const auto& neighbor : neighbors)
							{
								if (neighbor.x >= 0 && neighbor.x < rows && neighbor.y >= 0 && neighbor.y < cols &&
									Ref_Image->mask_mat.eg_mat(neighbor.x, neighbor.y) == 1 && Result_Image->at_result_valid(neighbor.x, neighbor.y)&&
									!Result_Image->at_result(neighbor.x, neighbor.y).valid &&
									!visited[neighbor.x][neighbor.y])
								{ 
									taskQueue.push({ neighbor, current });
									visited[neighbor.x][neighbor.y] = true;
									cv.notify_one();
								}
								else if(Result_Image->at_result_valid(neighbor.x, neighbor.y)
									&& Result_Image->at_result(neighbor.x, neighbor.y).valid &&
									!visited[neighbor.x][neighbor.y])
								{
									taskQueue.push({ neighbor, current });
									visited[neighbor.x][neighbor.y] = true;
									cv.notify_one();
								}
							}
						}
					}
					else
					{
						// 计算无效，允许重新处理
						std::lock_guard<std::mutex> lock(queueMutex);
						visited[current.x][current.y] = false;
					}
					{
						std::lock_guard<std::mutex> lock(queueMutex);
						activeThreads--;
						if (taskQueue.empty() && activeThreads.load() == 0) {
							done = true;  // 所有任务完成
							cv.notify_all();  // 通知所有线程退出
						}
					}
				}
			}
		};
		// 创建工作线程
		for (int i = 0; i < numThreads; ++i) 
		//for (int i = 0; i < 1; ++i)
		{
			workers.emplace_back(workerFunc);
		}
		// 等待所有线程完成
		for (auto& worker : workers) {
			worker.join();
		}
	}

	typedef float (*InterpFunction)(Image2D* Cur_Image, int tran_x_floor, int tran_y_floor, float tran_x_delta, float tran_y_delta);

	// 定义不同插值方法的实现
	inline float NearestInterpolation(Image2D* Cur_Image, int x, int y, float dx, float dy) {
		if (!Cur_Image->interpcoef_mat.valid_mat[x][y])
		{
			Cur_Image->get_bicvar_pixel(x, y, Interpolation_method::Neareast_Interpolation);
		}
		return Cur_Image->eg_mat(x, y);
	}

	inline float LinearInterpolation(Image2D* Cur_Image, int x, int y, float dx, float dy) {
		if (!Cur_Image->interpcoef_mat.valid_mat[x][y])
		{
			Cur_Image->get_bicvar_pixel(x, y, Interpolation_method::Liner_Interpolation);
		}
		return (Cur_Image->interpcoef_mat.eg_mat[x][y].InterpCoef_mat(0, 0) +
			Cur_Image->interpcoef_mat.eg_mat[x][y].InterpCoef_mat(0, 1) * dy) +
			(Cur_Image->interpcoef_mat.eg_mat[x][y].InterpCoef_mat(1, 0) +
				Cur_Image->interpcoef_mat.eg_mat[x][y].InterpCoef_mat(1, 1) * dy) * dx;
	}
	inline float CubicInterpolation(Image2D* Cur_Image, int x, int y, float dx, float dy) {
		if (!Cur_Image->interpcoef_mat.valid_mat[x][y])
		{
			Cur_Image->get_bicvar_pixel(x, y, Interpolation_method::Cubic_Interpolation);
		}
		float F1 = dx, F2 = F1 * dx, F3 = F2 * dx;
		float V1 = dy, V2 = V1 * dy, V3 = V2 * dy;
		
		return
			Cur_Image->interpcoef_mat.eg_mat[x][y].InterpCoef_mat(0, 0) + Cur_Image->interpcoef_mat.eg_mat[x][y].InterpCoef_mat(0, 1) * V1 
			+ Cur_Image->interpcoef_mat.eg_mat[x][y].InterpCoef_mat(0, 2) * V2 + Cur_Image->interpcoef_mat.eg_mat[x][y].InterpCoef_mat(0, 3) * V3 +
			(Cur_Image->interpcoef_mat.eg_mat[x][y].InterpCoef_mat(1, 0) + Cur_Image->interpcoef_mat.eg_mat[x][y].InterpCoef_mat(1, 1) * V1 
				+ Cur_Image->interpcoef_mat.eg_mat[x][y].InterpCoef_mat(1, 2) * V2 + Cur_Image->interpcoef_mat.eg_mat[x][y].InterpCoef_mat(1, 3) * V3) * F1 +
			(Cur_Image->interpcoef_mat.eg_mat[x][y].InterpCoef_mat(2, 0) + Cur_Image->interpcoef_mat.eg_mat[x][y].InterpCoef_mat(2, 1) * V1 
				+ Cur_Image->interpcoef_mat.eg_mat[x][y].InterpCoef_mat(2, 2) * V2 + Cur_Image->interpcoef_mat.eg_mat[x][y].InterpCoef_mat(2, 3) * V3) * F2 +
			(Cur_Image->interpcoef_mat.eg_mat[x][y].InterpCoef_mat(3, 0) + Cur_Image->interpcoef_mat.eg_mat[x][y].InterpCoef_mat(3, 1) * V1 
				+ Cur_Image->interpcoef_mat.eg_mat[x][y].InterpCoef_mat(3, 2) * V2 + Cur_Image->interpcoef_mat.eg_mat[x][y].InterpCoef_mat(3, 3) * V3) * F3;
	}

	inline float QuinticInterpolation(Image2D* Cur_Image, int x, int y, float dx, float dy) {
		if (!Cur_Image->interpcoef_mat.valid_mat[x][y])
		{
			Cur_Image->get_bicvar_pixel(x, y, Interpolation_method::Quintic_Interpolation);
		}
		float F1 = dx, F2 = F1 * dx, F3 = F2 * dx, F4 = F3 * dx, F5 = F4 * dx;
		float V1 = dy, V2 = V1 * dy, V3 = V2 * dy, V4 = V3 * dy, V5 = V4 * dy;
		const float* data = Cur_Image->interpcoef_mat.eg_mat[x][y].InterpCoef_mat.data();
		return
			(data[0] + data[1] * F1 + data[2] * F2 + data[3] * F3 + data[4] * F4 + data[5] * F5) +
			(data[6] + data[7] * F1 + data[8] * F2 + data[9] * F3 + data[10] * F4 + data[11] * F5) * V1 +
			(data[12] + data[13] * F1 + data[14] * F2 + data[15] * F3 + data[16] * F4 + data[17] * F5) * V2 +
			(data[18] + data[19] * F1 + data[20] * F2 + data[21] * F3 + data[22] * F4 + data[23] * F5) * V3 +
			(data[24] + data[25] * F1 + data[26] * F2 + data[27] * F3 + data[28] * F4 + data[29] * F5) * V4 +
			(data[30] + data[31] * F1 + data[32] * F2 + data[33] * F3 + data[34] * F4 + data[35] * F5) * V5;

	}
	void DIC_algorithm::calculation_icgn_pixel(Image2D* Ref_Image, Image2D* Cur_Image, Image2D_Result* Result_Image
		, int point_x, int point_y, const Eigen::MatrixXf& Cross_matrix, const int& Num_weight,
		int window_R, int search_R, float Min_corr, float Min_error
		, Eigen::MatrixXf& New_cur_matrix, Eigen::MatrixXf& Diff_std, Eigen::MatrixXf& Def_du, Eigen::MatrixXf& Def_dv
		, Eigen::MatrixXf& Def_dup1, Eigen::MatrixXf& Def_dup2, Eigen::MatrixXf& Def_dvp1, Eigen::MatrixXf& Def_dvp2
		, Eigen::MatrixXf& norm_diff_matrix, Eigen::MatrixXf& sub_diff_matrix, Eigen::MatrixXf& delta_x_matrix, Eigen::MatrixXf& delta_y_matrix
		, bool use_befor, float stop_g, int max_iter,
		Window_Cross_type cross, Interpolation_method interp)

	{
		int ii = point_x;
		int jj = point_y;

		if (!(Ref_Image->hess_mat.at_hess_valid(ii, jj) && Ref_Image->hess_mat.at_hess(ii, jj).valid))
		{
			return;
		}
		Result_Image->at_result(ii, jj).valid = false;
		float params[10] = { (float)ii, (float)jj,
							Result_Image->at_result(ii, jj).Displace_pixel.x, Result_Image->at_result(ii, jj).Displace_pixel.y
							, Result_Image->at_result(ii, jj).dvdp1, Result_Image->at_result(ii, jj).dvdp2,
							Result_Image->at_result(ii, jj).dudp1, Result_Image->at_result(ii, jj).dudp2, 0
			, std::numeric_limits<float>::max() };
		if (use_befor && Result_Image->at_result_before_valid(ii, jj) != false && Result_Image->at_result_befero(ii, jj).valid)
		{
			params[4] = Result_Image->at_result_befero(ii, jj).dvdp1;
			params[5] = Result_Image->at_result_befero(ii, jj).dvdp2;
			params[6] = Result_Image->at_result_befero(ii, jj).dudp1;
			params[7] = Result_Image->at_result_befero(ii, jj).dudp2;
		}
		int iter_now = 0;
		bool success = true;
		float mean_ref = Ref_Image->hess_mat.at_hess(ii, jj).mean_val;
		float std_ref = Ref_Image->hess_mat.at_hess(ii, jj).dev_val;
		Diff_std = Ref_Image->eg_mat.block(ii - window_R, jj - window_R, window_R * 2 + 1, window_R * 2 + 1);
		for (int pp = (ii - window_R); pp < (ii + window_R + 1); pp++)
		{
			int index_x = pp - ii + window_R;
			for (int qq = (jj - window_R); qq < (jj + window_R + 1); qq++)
			{
				int index_y = qq - jj + window_R;
				if (Cross_matrix(index_x, index_y))
				{
					Def_dv(index_x, index_y) = Ref_Image->interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 0);
					Def_du(index_x, index_y) = Ref_Image->interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 1);
				}
				else
				{
					Diff_std(index_x, index_y) = mean_ref;
					Def_du(index_x, index_y) = 0;
					Def_dv(index_x, index_y) = 0;
				}
			}
		}
		Diff_std = (Diff_std.array() - mean_ref) * std_ref;
		Def_dvp1 = Def_dv.array() * delta_x_matrix.array();
		Def_dvp2 = Def_dv.array() * delta_y_matrix.array();
		Def_dup1 = Def_du.array() * delta_x_matrix.array();
		Def_dup2 = Def_du.array() * delta_y_matrix.array();
		float mean_value;
		float dev_value;
		auto Fun = Ref_Image->hess_mat.at_hess(ii, jj).Hess_mat_inv;
		Eigen::MatrixXf Fs = Eigen::MatrixXf::Ones(1, 6);
		Eigen::MatrixXf Vs = Eigen::MatrixXf::Ones(6, 1);
		InterpFunction interpolate;
		switch (interp) {
		case Neareast_Interpolation:
			interpolate = NearestInterpolation;
			break;
		case Liner_Interpolation:
			interpolate = LinearInterpolation;
			break;
		case Cubic_Interpolation:
			interpolate = CubicInterpolation;
			break;
		case Quintic_Interpolation:
			interpolate = QuinticInterpolation;
			break;
		default:
			interpolate = CubicInterpolation;
			break;
		}
		float tran_x_delta;
		float tran_y_delta;
		int tran_x_floor;
		int tran_y_floor;
		float tran_x_temp;
		float tran_y_temp;
		float tran_x;
		float tran_y;
		int index_x;
		int index_y;
		float delta_x;
		float delta_y;
		float window_R2 = window_R * window_R;
		int window_2R1 = window_R * 2 + 1;
		int row_end = Cur_Image->eg_mat.rows() - 3;
		int col_end = Cur_Image->eg_mat.cols() - 3;
		float add_v;
		float add_u;
		float add_dvp1;
		float add_dvp2;
		float add_dup1;
		float add_dup2;
		float dp0_1;
		float dp1_0;
		float dp2;
		float dp5;
		float denominator;

#ifdef Mixed_acu
		Eigen::MatrixXd grad_cof = Eigen::MatrixXd::Zero(6, 1);
#else
		Eigen::MatrixXf grad_cof = Eigen::MatrixXf::Zero(6, 1);
#endif 
#ifdef Mixed_acu
		Eigen::MatrixXd delta_params = Eigen::MatrixXd::Zero(6, 1);
#else
		Eigen::MatrixXf delta_params = Eigen::MatrixXf::Zero(6, 1);
#endif 
		bool use_round = (interp == Neareast_Interpolation);
		while ((iter_now++) < max_iter && params[9] > stop_g && success)
		{
			mean_value = 0;
			dev_value = 0;
			for (int pp = (ii - window_R); pp < (ii + window_R + 1); ++pp)
			{
				if (!success)
				{
					break;
				}
				delta_x = pp - ii;
				index_x = delta_x + window_R;
				tran_x_temp = pp + params[2] + params[4] * delta_x;
				tran_y_temp = params[3] + params[6] * delta_x;

				for (int qq = (jj - window_R); qq < (jj + window_R + 1); ++qq)
				{
					index_y = qq - jj + window_R;
					if (Cross_matrix(index_x, index_y))
					{
						delta_y = qq - jj;
						tran_x = tran_x_temp + params[5] * delta_y;
						tran_y = qq + tran_y_temp + params[7] * delta_y;
						tran_x_floor = use_round ? round(tran_x) : floor(tran_x);
						tran_y_floor = use_round ? round(tran_y) : floor(tran_y);
						tran_x_delta = tran_x - (float)tran_x_floor;
						tran_y_delta = tran_y - (float)tran_y_floor;
						if (tran_x_floor < 2 || tran_y_floor < 2 ||
							tran_x_floor >= (row_end) || tran_y_floor >= (col_end))
						{
							success = false;
							break;
						}
						New_cur_matrix(index_x, index_y) = interpolate(Cur_Image, tran_x_floor, tran_y_floor, tran_x_delta, tran_y_delta);
					}
					else
					{
						New_cur_matrix(index_x, index_y) = 0;
					}

				}
			}
			mean_value = New_cur_matrix.sum();
			if (!success)
			{
				break;
			}
			mean_value /= (float)Num_weight;

			for (int pp = 0; pp < window_2R1; ++pp)
			{
				for (int qq = 0; qq < window_2R1; ++qq)
				{
					if (!Cross_matrix(pp, qq))
					{
						New_cur_matrix(pp, qq) = mean_value;
					}
				}
			}
			sub_diff_matrix = New_cur_matrix.array() - mean_value;
			dev_value = (sub_diff_matrix.array().square()).sum();
			dev_value = sqrt(dev_value);
			if (std::abs(dev_value) >= std::numeric_limits<float>::epsilon())
			{
				dev_value = 1 / dev_value;
			}
			else
			{
				success = false;
				break;
			}

			sub_diff_matrix = sub_diff_matrix * dev_value;
			params[8] = 0;
			norm_diff_matrix = Diff_std - sub_diff_matrix;
			grad_cof(0) = (norm_diff_matrix.array() * Def_dv.array()).sum();
			grad_cof(1) = (norm_diff_matrix.array() * Def_du.array()).sum();
			grad_cof(2) = (norm_diff_matrix.array() * Def_dvp1.array()).sum();
			grad_cof(3) = (norm_diff_matrix.array() * Def_dvp2.array()).sum();
			grad_cof(4) = (norm_diff_matrix.array() * Def_dup1.array()).sum();
			grad_cof(5) = (norm_diff_matrix.array() * Def_dup2.array()).sum();
			grad_cof = grad_cof * (-2.0f * std_ref);

			delta_params = Fun * grad_cof;
			params[9] = sqrt(delta_params(0) * delta_params(0) + delta_params(1) * delta_params(1)
				+ delta_params(2) * delta_params(2) * window_R2
				+ delta_params(3) * delta_params(3) * window_R2
				+ delta_params(4) * delta_params(4) * window_R2
				+ delta_params(5) * delta_params(5) * window_R2);
			denominator = delta_params(5) + delta_params(2) + delta_params(5) * delta_params(2) - delta_params(4) * delta_params(3) + 1;
			if (!(std::abs(denominator) >= std::numeric_limits<float>::epsilon()))
			{
				success = false;
				break;
			}
			denominator = 1 / denominator;
			add_v = params[2];
			add_u = params[3];
			add_dvp1 = params[4] + 1;
			add_dvp2 = params[5];
			add_dup1 = params[6];
			add_dup2 = params[7] + 1;
			dp0_1 = delta_params(0) * (1 + delta_params(5)) - delta_params(1) * delta_params(3);
			dp1_0 = delta_params(1) * (1 + delta_params(2)) - delta_params(0) * delta_params(4);
			dp2 = delta_params(2) + 1;
			dp5 = delta_params(5) + 1;
			params[2] = add_v - (add_dvp1 * (dp0_1) +
				add_dvp2 * (dp1_0)) * denominator;
			params[3] = add_u - (add_dup2 * (dp1_0) +
				add_dup1 * (dp0_1)) * denominator;
			params[4] = (dp5 * add_dvp1 - delta_params(4) * add_dvp2) * denominator - 1;
			params[5] = (add_dvp2 * dp2 - delta_params(3) * add_dvp1) * denominator;
			params[6] = (add_dup1 * dp5 - delta_params(4) * add_dup2) * denominator;
			params[7] = (dp2 * add_dup2 - delta_params(3) * add_dup1) * denominator - 1;

		}
		if (success)
		{
			float sum_mm = (Diff_std.array() * sub_diff_matrix.array()).sum();
			float sum_r = Diff_std.array().square().sum();
			float sum_c = sub_diff_matrix.array().square().sum();
			if (sum_r * sum_c != 0)
			{
				float ncc = sum_mm / sqrt(sum_r * sum_c);
				if (ncc > Min_corr)
				{
					Result_Image->at_result(ii, jj).Cur_pixel.x = ii + params[2];
					Result_Image->at_result(ii, jj).Cur_pixel.y = jj + params[3];
					Result_Image->at_result(ii, jj).Displace_pixel.x = params[2];
					Result_Image->at_result(ii, jj).Displace_pixel.y = params[3];

					Result_Image->at_result(ii, jj).dvdp1 = params[4];
					Result_Image->at_result(ii, jj).dvdp2 = params[5];
					Result_Image->at_result(ii, jj).dudp1 = params[6];
					Result_Image->at_result(ii, jj).dudp2 = params[7];
					Result_Image->at_result(ii, jj).C_LS = params[8];
					Result_Image->at_result(ii, jj).NCC = ncc;
					Result_Image->at_result(ii, jj).grad = params[9];
					Result_Image->at_result(ii, jj).iter = iter_now;
					Result_Image->at_result(ii, jj).C_LS_ABS = sqrt(params[8] / Num_weight);
					Result_Image->at_result(ii, jj).valid = true;
				}
				else
				{
					Result_Image->at_result(ii, jj).NCC = ncc;
					Result_Image->at_result(ii, jj).error_type = DIC_failed_type::Out_of_icgn_error;
				}
			}
			else
			{
				Result_Image->at_result(ii, jj).error_type = DIC_failed_type::No_texture;
			}
		}
		else
		{
			Result_Image->at_result(ii, jj).error_type = DIC_failed_type::Out_of_borded;
		}
	}

	void DIC_algorithm::calculation_icgn_pixel_point(Image2D* Ref_Image, Image2D* Cur_Image, DIC_Result_2D_struct_point* Result_Image
		, int point_x, int point_y, const Eigen::MatrixXf& Cross_matrix, const int& Num_weight,
		int window_R, int search_R, float Min_corr, float Min_error
		, Eigen::MatrixXf& New_cur_matrix, Eigen::MatrixXf& Diff_std, Eigen::MatrixXf& Def_du, Eigen::MatrixXf& Def_dv
		, Eigen::MatrixXf& Def_dup1, Eigen::MatrixXf& Def_dup2, Eigen::MatrixXf& Def_dvp1, Eigen::MatrixXf& Def_dvp2
		, Eigen::MatrixXf& norm_diff_matrix, Eigen::MatrixXf& sub_diff_matrix, Eigen::MatrixXf& delta_x_matrix, Eigen::MatrixXf& delta_y_matrix
		, float stop_g, int max_iter,
		Window_Cross_type cross, Interpolation_method interp)

	{
		int ii = point_x;
		int jj = point_y;

		if (!(Ref_Image->hess_mat.at_hess_valid(ii, jj) && Ref_Image->hess_mat.at_hess(ii, jj).valid))
		{
			return;
		}
		Result_Image->valid = false;
		float params[10] = { (float)ii, (float)jj,
							Result_Image->Displace_pixel.x, Result_Image->Displace_pixel.y
							, Result_Image->dvdp1, Result_Image->dvdp2,
							Result_Image->dudp1, Result_Image->dudp2, 0
			, std::numeric_limits<float>::max() };
		int iter_now = 0;
		bool success = true;
		float mean_ref = Ref_Image->hess_mat.at_hess(ii, jj).mean_val;
		float std_ref = Ref_Image->hess_mat.at_hess(ii, jj).dev_val;
		Diff_std = Ref_Image->eg_mat.block(ii - window_R, jj - window_R, window_R * 2 + 1, window_R * 2 + 1);
		for (int pp = (ii - window_R); pp < (ii + window_R + 1); pp++)
		{
			int index_x = pp - ii + window_R;
			for (int qq = (jj - window_R); qq < (jj + window_R + 1); qq++)
			{
				int index_y = qq - jj + window_R;
				if (Cross_matrix(index_x, index_y))
				{
					Def_dv(index_x, index_y) = Ref_Image->interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 0);
					Def_du(index_x, index_y) = Ref_Image->interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 1);
				}
			}
		}
		Diff_std = (Diff_std.array() - mean_ref) * std_ref;
		Def_dvp1 = Def_dv.array() * delta_x_matrix.array();
		Def_dvp2 = Def_dv.array() * delta_y_matrix.array();
		Def_dup1 = Def_du.array() * delta_x_matrix.array();
		Def_dup2 = Def_du.array() * delta_y_matrix.array();
		float mean_value;
		float dev_value;
		auto Fun = Ref_Image->hess_mat.at_hess(ii, jj).Hess_mat_inv;
		Eigen::MatrixXf Fs = Eigen::MatrixXf::Ones(1, 6);
		Eigen::MatrixXf Vs = Eigen::MatrixXf::Ones(6, 1);
		InterpFunction interpolate;
		switch (interp) {
		case Neareast_Interpolation:
			interpolate = NearestInterpolation;
			break;
		case Liner_Interpolation:
			interpolate = LinearInterpolation;
			break;
		case Cubic_Interpolation:
			interpolate = CubicInterpolation;
			break;
		case Quintic_Interpolation:
			interpolate = QuinticInterpolation;
			break;
		default:
			interpolate = CubicInterpolation;
			break;
		}
		float tran_x_delta;
		float tran_y_delta;
		int tran_x_floor;
		int tran_y_floor;
		float tran_x_temp;
		float tran_y_temp;
		float tran_x;
		float tran_y;
		int index_x;
		int index_y;
		float delta_x;
		float delta_y;
		float window_R2 = window_R * window_R;
		int window_2R1 = window_R * 2 + 1;
		int row_end = Cur_Image->eg_mat.rows() - 3;
		int col_end = Cur_Image->eg_mat.cols() - 3;
		float add_v;
		float add_u;
		float add_dvp1;
		float add_dvp2;
		float add_dup1;
		float add_dup2;
		float dp0_1;
		float dp1_0;
		float dp2;
		float dp5;
		float denominator;

#ifdef Mixed_acu
		Eigen::MatrixXd grad_cof = Eigen::MatrixXd::Zero(6, 1);
#else
		Eigen::MatrixXf grad_cof = Eigen::MatrixXf::Zero(6, 1);
#endif 
#ifdef Mixed_acu
		Eigen::MatrixXd delta_params = Eigen::MatrixXd::Zero(6, 1);
#else
		Eigen::MatrixXf delta_params = Eigen::MatrixXf::Zero(6, 1);
#endif 
		bool use_round = (interp == Neareast_Interpolation);
		while ((iter_now++) < max_iter && params[9] > stop_g && success)
		{
			mean_value = 0;
			dev_value = 0;
			for (int pp = (ii - window_R); pp < (ii + window_R + 1); ++pp)
			{
				if (!success)
				{
					break;
				}
				delta_x = pp - ii;
				index_x = delta_x + window_R;
				tran_x_temp = pp + params[2] + params[4] * delta_x;
				tran_y_temp = params[3] + params[6] * delta_x;

				for (int qq = (jj - window_R); qq < (jj + window_R + 1); ++qq)
				{
					index_y = qq - jj + window_R;
					if (Cross_matrix(index_x, index_y))
					{
						delta_y = qq - jj;
						tran_x = tran_x_temp + params[5] * delta_y;
						tran_y = qq + tran_y_temp + params[7] * delta_y;
						tran_x_floor = use_round ? round(tran_x) : floor(tran_x);
						tran_y_floor = use_round ? round(tran_y) : floor(tran_y);
						tran_x_delta = tran_x - (float)tran_x_floor;
						tran_y_delta = tran_y - (float)tran_y_floor;
						if (tran_x_floor < 2 || tran_y_floor < 2 ||
							tran_x_floor >= (row_end) || tran_y_floor >= (col_end))
						{
							success = false;
							break;
						}
						New_cur_matrix(index_x, index_y) = interpolate(Cur_Image, tran_x_floor, tran_y_floor, tran_x_delta, tran_y_delta);
					}
					else
					{
						New_cur_matrix(index_x, index_y) = 0;
					}

				}
			}
			mean_value = New_cur_matrix.sum();
			if (!success)
			{
				break;
			}
			mean_value /= (float)Num_weight;

			for (int pp = 0; pp < window_2R1; ++pp)
			{
				for (int qq = 0; qq < window_2R1; ++qq)
				{
					if (!Cross_matrix(pp, qq))
					{
						New_cur_matrix(pp, qq) = mean_value;
					}
				}
			}
			sub_diff_matrix = New_cur_matrix.array() - mean_value;
			dev_value = (sub_diff_matrix.array().square()).sum();
			dev_value = sqrt(dev_value);
			if (std::abs(dev_value) >= std::numeric_limits<float>::epsilon())
			{
				dev_value = 1 / dev_value;
			}
			else
			{
				success = false;
				break;
			}


			params[8] = 0;
			sub_diff_matrix = sub_diff_matrix * dev_value;
			norm_diff_matrix = Diff_std - sub_diff_matrix;
			grad_cof(0) = (norm_diff_matrix.array() * Def_dv.array()).sum();
			grad_cof(1) = (norm_diff_matrix.array() * Def_du.array()).sum();
			grad_cof(2) = (norm_diff_matrix.array() * Def_dvp1.array()).sum();
			grad_cof(3) = (norm_diff_matrix.array() * Def_dvp2.array()).sum();
			grad_cof(4) = (norm_diff_matrix.array() * Def_dup1.array()).sum();
			grad_cof(5) = (norm_diff_matrix.array() * Def_dup2.array()).sum();
			grad_cof = grad_cof * (-2.0f * std_ref);

			delta_params = Fun * grad_cof;
			params[9] = sqrt(delta_params(0) * delta_params(0) + delta_params(1) * delta_params(1)
				+ delta_params(2) * delta_params(2) * window_R2
				+ delta_params(3) * delta_params(3) * window_R2
				+ delta_params(4) * delta_params(4) * window_R2
				+ delta_params(5) * delta_params(5) * window_R2);
			denominator = delta_params(5) + delta_params(2) + delta_params(5) * delta_params(2) - delta_params(4) * delta_params(3) + 1;
			if (!(std::abs(denominator) >= std::numeric_limits<float>::epsilon()))
			{
				success = false;
				break;
			}
			denominator = 1 / denominator;
			add_v = params[2];
			add_u = params[3];
			add_dvp1 = params[4] + 1;
			add_dvp2 = params[5];
			add_dup1 = params[6];
			add_dup2 = params[7] + 1;
			dp0_1 = delta_params(0) * (1 + delta_params(5)) - delta_params(1) * delta_params(3);
			dp1_0 = delta_params(1) * (1 + delta_params(2)) - delta_params(0) * delta_params(4);
			dp2 = delta_params(2) + 1;
			dp5 = delta_params(5) + 1;
			params[2] = add_v - (add_dvp1 * (dp0_1)+
				add_dvp2 * (dp1_0)) * denominator;
			params[3] = add_u - (add_dup2 * (dp1_0)+
				add_dup1 * (dp0_1)) * denominator;
			params[4] = (dp5 * add_dvp1 - delta_params(4) * add_dvp2) * denominator - 1;
			params[5] = (add_dvp2 * dp2 - delta_params(3) * add_dvp1) * denominator;
			params[6] = (add_dup1 * dp5 - delta_params(4) * add_dup2) * denominator;
			params[7] = (dp2 * add_dup2 - delta_params(3) * add_dup1) * denominator - 1;

		}
		if (success)
		{
			float sum_mm = (Diff_std.array() * sub_diff_matrix.array()).sum();
			float sum_r = Diff_std.array().square().sum();
			float sum_c = sub_diff_matrix.array().square().sum();
			if (sum_r * sum_c != 0)
			{
				float ncc = sum_mm / sqrt(sum_r * sum_c);
				if (ncc > Min_corr)
				{
					Result_Image->Cur_pixel.x = ii + params[2];
					Result_Image->Cur_pixel.y = jj + params[3];
					Result_Image->Displace_pixel.x = params[2];
					Result_Image->Displace_pixel.y = params[3];
					Result_Image->dvdp1 = params[4];
					Result_Image->dvdp2 = params[5];
					Result_Image->dudp1 = params[6];
					Result_Image->dudp2 = params[7];
					Result_Image->NCC = ncc;
					Result_Image->valid = true;
				}
				else
				{
					Result_Image->NCC = ncc;
					Result_Image->valid = false;
				}
			}
			else
			{
				Result_Image->valid = false;
			}
		}
		else
		{
			Result_Image->valid = false;
		}
	}

	void DIC_algorithm::calculation_icgn_sind2(
		Image2D* Ref_Image, Image2D* Cur_Image, Image2D_Result* Result_Image,
		std::vector<Pixel_2D_struct> Sind, Eigen::MatrixXf Cross_matrix, int Num_weight,
		int window_R, int Step, int search_R, float Min_corr, float Min_error, float stop_g,
		int max_iter, Window_Cross_type cross, Interpolation_method interp)
	{
		if (Sind.size() == 0)
		{
			return;
		}
		int rows = Ref_Image->eg_mat.rows();
		int cols = Ref_Image->eg_mat.cols();
		std::vector<std::vector<bool>> visited(rows, std::vector<bool>(cols, false));
		std::queue<Task> taskQueue;
		std::mutex queueMutex;  // 保护任务队列和 visited
		std::condition_variable cv;  // 用于通知任务队列的变化
		std::atomic<bool> done(false);  // 标识任务是否完成
		std::atomic<int> activeThreads(0);  // 当前活动线程数
		// 将初始种子点加入任务队列
		{
			std::lock_guard<std::mutex> lock(queueMutex);
			for (const auto& seed : Sind) {
				taskQueue.push({ seed, seed });  // 初始任务的父像素为自身
				visited[seed.x][seed.y] = true;
			}
		}
		// 线程数等于硬件并发支持的线程数
		int numThreads;
		if (std::thread::hardware_concurrency() == 0)
		{
			numThreads = 8;
		}
		else
		{
			numThreads = std::thread::hardware_concurrency() - Thread_for_show;
			numThreads = numThreads <= 0 ? 1 : numThreads;
		}
		std::vector<std::thread> workers;
		// 工作线程函数
		auto workerFunc = [&]() {
			Eigen::MatrixXf New_cur_matrix = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
			Eigen::MatrixXf Diff_std = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
			Eigen::MatrixXf Def_du = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
			Eigen::MatrixXf Def_dv = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
			Eigen::MatrixXf Def_dup1 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
			Eigen::MatrixXf Def_dup2 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
			Eigen::MatrixXf Def_dvp1 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
			Eigen::MatrixXf Def_dvp2 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
			Eigen::MatrixXf Def_dup3 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
			Eigen::MatrixXf Def_dup4 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
			Eigen::MatrixXf Def_dup5 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
			Eigen::MatrixXf Def_dvp3 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
			Eigen::MatrixXf Def_dvp4 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
			Eigen::MatrixXf Def_dvp5 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
			Eigen::MatrixXf norm_diff_matrix = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
			Eigen::MatrixXf sub_diff_matrix = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
			Eigen::MatrixXf delta_x_matrix = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
			Eigen::MatrixXf delta_y_matrix = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1); for (int pp = (-window_R); pp < (+window_R + 1); pp++)
			{
				int index_x = pp + window_R;
				for (int qq = (-window_R); qq < (+window_R + 1); qq++)
				{
					int index_y = qq + window_R;
					//if (Cross_matrix(index_x, index_y))
					{
						delta_x_matrix(index_x, index_y) = pp;
						delta_y_matrix(index_x, index_y) = qq;
					}
				}
			}
			while (true) {
				Task task;
				{
					std::unique_lock<std::mutex> lock(queueMutex);
					// 等待任务队列非空或任务完成
					cv.wait(lock, [&]() { return !taskQueue.empty() || done.load(); });
					if (done.load() && taskQueue.empty()) {
						break; // 任务完成，退出
					}
					// 取出任务
					task = taskQueue.front();
					taskQueue.pop();
					activeThreads++;
				}
				// 处理任务
				Pixel_2D_struct current = task.current;
				Pixel_2D_struct parent = task.parent;
				if (Result_Image->at_result_valid(current.x, current.y))
				{
					if (!Result_Image->at_result(current.x, current.y).valid)
					{
						if (Result_Image->need_stop)
						{
							return;
						}
						// 计算位移基于父像素
						float delta_x_neighbor = static_cast<float>(current.x - parent.x);
						float delta_y_neighbor = static_cast<float>(current.y - parent.y);
						//if (Result_Image->at_result_valid(current.x, current.y) == false)
						//{
						//	Result_Image->alloc_mem_result(current.x, current.y);
						//}
						auto& result_temp = Result_Image->at_result(parent.x, parent.y);
						auto& result_curr = Result_Image->at_result(current.x, current.y);
						// 更新位移
						result_curr.Displace_pixel.x =
							result_temp.Displace_pixel.x
							+ result_temp.dvdp1 * delta_x_neighbor
							+ result_temp.dvdp2 * delta_y_neighbor;
						result_curr.Displace_pixel.y =
							result_temp.Displace_pixel.y
							+ result_temp.dudp1 * delta_x_neighbor
							+ result_temp.dudp2 * delta_y_neighbor;
						// 复制梯度信息
						result_curr.dudp1 = result_temp.dudp1;
						result_curr.dudp2 = result_temp.dudp2;
						result_curr.dvdp1 = result_temp.dvdp1;
						result_curr.dvdp2 = result_temp.dvdp2;
						// 初始化有效性标记
						result_curr.valid = false;
						result_curr.valid_first = true;
						// 第一次计算
						calculation_icgn_pixel2(Ref_Image, Cur_Image, Result_Image, current.x, current.y,
							Cross_matrix, Num_weight, window_R, search_R, Min_corr, Min_error
							, New_cur_matrix, Diff_std, Def_du, Def_dv
							, Def_dup1, Def_dup2, Def_dup3, Def_dup4, Def_dup5
							, Def_dvp1, Def_dvp2, Def_dvp3, Def_dvp4, Def_dvp5
							, norm_diff_matrix, sub_diff_matrix, delta_x_matrix, delta_y_matrix, false, stop_g, max_iter, cross, interp);
						// 如果第一次计算无效且之前有效，重新计算
						if ((!result_curr.valid
							&& Result_Image->at_result_before_valid(current.x, current.y) != false && Result_Image->at_result_befero(current.x, current.y).valid))
						{
							calculation_icgn_pixel2(Ref_Image, Cur_Image, Result_Image, current.x, current.y,
								Cross_matrix, Num_weight, window_R, search_R, Min_corr, Min_error
								, New_cur_matrix, Diff_std, Def_du, Def_dv
								, Def_dup1, Def_dup2, Def_dup3, Def_dup4, Def_dup5
								, Def_dvp1, Def_dvp2, Def_dvp3, Def_dvp4, Def_dvp5
								, norm_diff_matrix, sub_diff_matrix, delta_x_matrix, delta_y_matrix, true, stop_g, max_iter, cross, interp);
						}
						// 如果该点计算有效，加入队列
					}
					if (Result_Image->at_result(current.x, current.y).valid)
					{
						std::vector<Pixel_2D_struct> neighbors = {
							Pixel_2D_struct{current.x - Step, current.y},
							Pixel_2D_struct{current.x + Step, current.y},
							Pixel_2D_struct{current.x, current.y - Step},
							Pixel_2D_struct{current.x, current.y + Step}
						};
						{
							std::lock_guard<std::mutex> lock(queueMutex);
							Result_Image->valid_points++;
							for (const auto& neighbor : neighbors)
							{
								if (neighbor.x >= 0 && neighbor.x < rows && neighbor.y >= 0 && neighbor.y < cols &&
									Ref_Image->mask_mat.eg_mat(neighbor.x, neighbor.y) == 1 && Result_Image->at_result_valid(neighbor.x, neighbor.y)
										&& !Result_Image->at_result(neighbor.x, neighbor.y).valid &&
									!visited[neighbor.x][neighbor.y])
								{
									taskQueue.push({ neighbor, current }); // 设置当前像素为新任务的父像素
									visited[neighbor.x][neighbor.y] = true;
									cv.notify_one();
								}
								else if (Result_Image->at_result_valid(neighbor.x, neighbor.y)
									&& Result_Image->at_result(neighbor.x, neighbor.y).valid &&
									!visited[neighbor.x][neighbor.y])
								{
									taskQueue.push({ neighbor, current });
									visited[neighbor.x][neighbor.y] = true;
									cv.notify_one();
								}
							}
						}
					}
					else
					{
						// 计算无效，允许重新处理
						std::lock_guard<std::mutex> lock(queueMutex);
						visited[current.x][current.y] = false;
					}
					{
						std::lock_guard<std::mutex> lock(queueMutex);
						activeThreads--;
						if (taskQueue.empty() && activeThreads.load() == 0) {
							done = true;  // 所有任务完成
							cv.notify_all();  // 通知所有线程退出
						}
					}
				}
			}
		};
		// 创建工作线程
		for (int i = 0; i < numThreads; ++i) {
			workers.emplace_back(workerFunc);
		}
		// 等待所有线程完成
		for (auto& worker : workers) {
			worker.join();
		}
	}


	void DIC_algorithm::calculation_icgn_pixel2(Image2D* Ref_Image, Image2D* Cur_Image, Image2D_Result* Result_Image
		, int point_x, int point_y, const Eigen::MatrixXf &Cross_matrix, const int& Num_weight,
		int window_R, int search_R, float Min_corr, float Min_error
		, Eigen::MatrixXf& New_cur_matrix, Eigen::MatrixXf& Diff_std, Eigen::MatrixXf& Def_du, Eigen::MatrixXf& Def_dv
		, Eigen::MatrixXf& Def_dup1, Eigen::MatrixXf& Def_dup2, Eigen::MatrixXf& Def_dup3, Eigen::MatrixXf& Def_dup4, Eigen::MatrixXf& Def_dup5
		, Eigen::MatrixXf& Def_dvp1, Eigen::MatrixXf& Def_dvp2, Eigen::MatrixXf& Def_dvp3, Eigen::MatrixXf& Def_dvp4, Eigen::MatrixXf& Def_dvp5
		, Eigen::MatrixXf& norm_diff_matrix, Eigen::MatrixXf& sub_diff_matrix
		, Eigen::MatrixXf& delta_x_matrix, Eigen::MatrixXf& delta_y_matrix
		, bool use_befor, float stop_g, int max_iter,
		Window_Cross_type cross, Interpolation_method interp)

	{
		int ii = point_x;
		int jj = point_y;
		if (!(Ref_Image->hess_mat.at_hess2_valid(ii, jj) && Ref_Image->hess_mat.at_hess2(ii, jj).valid))
		{
			return;
		}
		Result_Image->at_result(ii, jj).valid = false;
		float params[16] = { (float)ii, (float)jj,
							Result_Image->at_result(ii, jj).Displace_pixel.x, Result_Image->at_result(ii, jj).Displace_pixel.y
							, Result_Image->at_result(ii, jj).dvdp1, Result_Image->at_result(ii, jj).dvdp2, Result_Image->at_result(ii, jj).dvdp3, Result_Image->at_result(ii, jj).dvdp4, Result_Image->at_result(ii, jj).dvdp5,
							Result_Image->at_result(ii, jj).dudp1, Result_Image->at_result(ii, jj).dudp2, Result_Image->at_result(ii, jj).dudp3, Result_Image->at_result(ii, jj).dudp4, Result_Image->at_result(ii, jj).dudp5
							, 0, std::numeric_limits<float>::max() };
		if (use_befor && Result_Image->at_result_befero(ii, jj).valid)
		{
			params[4] = Result_Image->at_result_befero(ii, jj).dvdp1;
			params[5] = Result_Image->at_result_befero(ii, jj).dvdp2;
			params[6] = Result_Image->at_result_befero(ii, jj).dvdp3;
			params[7] = Result_Image->at_result_befero(ii, jj).dvdp4;
			params[8] = Result_Image->at_result_befero(ii, jj).dvdp5;
			params[9] = Result_Image->at_result_befero(ii, jj).dudp1;
			params[10] = Result_Image->at_result_befero(ii, jj).dudp2;
			params[11] = Result_Image->at_result_befero(ii, jj).dudp3;
			params[12] = Result_Image->at_result_befero(ii, jj).dudp4;
			params[13] = Result_Image->at_result_befero(ii, jj).dudp5;
		}
		int iter_now = 0;
		bool success = true;
		float F[6];
		float V[6];

		float mean_value = 0;
		float dev_value = 0;



		InterpFunction interpolate;
		switch (interp) {
		case Neareast_Interpolation:
			interpolate = NearestInterpolation;
			break;
		case Liner_Interpolation:
			interpolate = LinearInterpolation;
			break;
		case Cubic_Interpolation:
			interpolate = CubicInterpolation;
			break;
		case Quintic_Interpolation:
			interpolate = QuinticInterpolation;
			break;
		default:
			interpolate = CubicInterpolation;
			break;
		}

		float mean_ref = Ref_Image->hess_mat.at_hess2(ii, jj).mean_val;
		float std_ref = Ref_Image->hess_mat.at_hess2(ii, jj).dev_val;
		auto Fun = Ref_Image->hess_mat.at_hess2(ii, jj).Hess_mat_inv;

		Diff_std = Ref_Image->eg_mat.block(ii - window_R, jj - window_R, window_R * 2 + 1, window_R * 2 + 1);
		for (int pp = (ii - window_R); pp < (ii + window_R + 1); pp++)
		{
			int index_x = pp - ii + window_R;
			float delta_x = pp - ii;
			for (int qq = (jj - window_R); qq < (jj + window_R + 1); qq++)
			{
				int index_y = qq - jj + window_R;
				float delta_y = qq - jj;
				if (Cross_matrix(index_x, index_y))
				{
					Def_dv(index_x, index_y) = Ref_Image->interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 0);
					Def_du(index_x, index_y) = Ref_Image->interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 1);
				}
			}
		}

		Diff_std = (Diff_std.array() - mean_ref) * std_ref;
		Def_dvp1 = Def_dv.array() * delta_x_matrix.array();
		Def_dvp2 = Def_dv.array() * delta_y_matrix.array();
		Def_dvp3 = Def_dvp1.array() * delta_x_matrix.array() * 0.5;
		Def_dvp4 = Def_dvp1.array() * delta_y_matrix.array();
		Def_dvp5 = Def_dvp2.array() * delta_y_matrix.array() * 0.5;
		Def_dup1 = Def_du.array() * delta_x_matrix.array();
		Def_dup2 = Def_du.array() * delta_y_matrix.array();
		Def_dup3 = Def_dup1.array() * delta_x_matrix.array() * 0.5;
		Def_dup4 = Def_dup1.array() * delta_y_matrix.array();
		Def_dup5 = Def_dup2.array() * delta_y_matrix.array() * 0.5;

#ifdef Mixed_acu
		Eigen::MatrixXd grad_cof = Eigen::MatrixXd::Zero(12, 1);
#else
		Eigen::MatrixXf grad_cof = Eigen::MatrixXf::Zero(12, 1);
#endif 
		float tran_x_temp;
		float tran_y_temp;
		int index_x;
		float delta_x;
		int index_y;
		float delta_y;
		int tran_x_floor;
		int tran_y_floor;
		float tran_x;
		float tran_y;
		float tran_x_delta;
		float tran_y_delta;
		int window_2R1 = window_R * 2 + 1;
		int row_end = Cur_Image->eg_mat.rows() - 3;
		int col_end = Cur_Image->eg_mat.cols() - 3;
		bool use_round = (interp == Neareast_Interpolation);
		Eigen::MatrixXf P_now = Eigen::MatrixXf::Zero(6, 6);
		Eigen::MatrixXf P_delta = Eigen::MatrixXf::Zero(6, 6);
		float window_R2 = window_R * window_R;
		float window_R4 = window_R2 * window_R2;
		Eigen::MatrixXf X_now = Eigen::MatrixXf::Zero(6, 6);
		while ((iter_now++) < max_iter && params[15] > stop_g && success)
		{
			dev_value = 0;
			for (int pp = (ii - window_R); pp < (ii + window_R + 1); pp++)
			{
				if (!success)
				{
					break;
				}
				index_x = pp - ii + window_R;
				delta_x = pp - ii;
				tran_x_temp = pp + params[2] + params[4] * delta_x + params[6] * delta_x * delta_x * 0.5;
				tran_y_temp = params[3] + params[9] * delta_x + params[11] * delta_x * delta_x * 0.5;
				for (int qq = (jj - window_R); qq < (jj + window_R + 1); qq++)
				{
					index_y = qq - jj + window_R;
					if (Cross_matrix(index_x, index_y))
					{
						delta_y = qq - jj;
						tran_x = tran_x_temp  + params[5] * delta_y + params[7] * delta_x * delta_y + params[8] * delta_y * delta_y * 0.5;
						tran_y = qq + tran_y_temp + params[10] * delta_y + params[12] * delta_x * delta_y + params[13] * delta_y * delta_y * 0.5;

						tran_x_floor = use_round ? round(tran_x) : floor(tran_x);
						tran_y_floor = use_round ? round(tran_y) : floor(tran_y);
						tran_x_delta = tran_x - (float)tran_x_floor;
						tran_y_delta = tran_y - (float)tran_y_floor;
						if (tran_x_floor < 2 || tran_y_floor < 2 ||
							tran_x_floor >= row_end || tran_y_floor >= col_end)
						{
							success = false;
							break;
						}

						New_cur_matrix(index_x, index_y) = interpolate(Cur_Image, tran_x_floor, tran_y_floor, tran_x_delta, tran_y_delta);
					}
					else
					{
						New_cur_matrix(index_x, index_y) = 0;
					}
				}
			}
			mean_value = New_cur_matrix.sum()/(float)Num_weight;
			for (int pp = 0; pp < window_2R1; ++pp)
			{
				for (int qq = 0; qq < window_2R1; ++qq)
				{
					if (!Cross_matrix(pp, qq))
					{
						New_cur_matrix(pp, qq) = mean_value;
					}
				}
			}
			sub_diff_matrix = New_cur_matrix.array() - mean_value;
			dev_value = (sub_diff_matrix.array().square()).sum();
			dev_value = sqrt(dev_value);
			if (std::abs(dev_value) >= std::numeric_limits<float>::epsilon())
			{
				dev_value = 1 / dev_value;
			}
			else
			{
				success = false;
				break;
			}
			params[14] = 0;

			sub_diff_matrix = sub_diff_matrix * dev_value;
			norm_diff_matrix = Diff_std - sub_diff_matrix;
			params[14] = (norm_diff_matrix.array().square()).sum();
			grad_cof(0) = (norm_diff_matrix.array() * Def_dv.array()).sum();
			grad_cof(1) = (norm_diff_matrix.array() * Def_du.array()).sum();
			grad_cof(2) = (norm_diff_matrix.array() * Def_dvp1.array()).sum();
			grad_cof(3) = (norm_diff_matrix.array() * Def_dvp2.array()).sum();
			grad_cof(4) = (norm_diff_matrix.array() * Def_dvp3.array()).sum();
			grad_cof(5) = (norm_diff_matrix.array() * Def_dvp4.array()).sum();
			grad_cof(6) = (norm_diff_matrix.array() * Def_dvp5.array()).sum();
			grad_cof(7) = (norm_diff_matrix.array() * Def_dup1.array()).sum();
			grad_cof(8) = (norm_diff_matrix.array() * Def_dup2.array()).sum();
			grad_cof(9) = (norm_diff_matrix.array() * Def_dup3.array()).sum();
			grad_cof(10) = (norm_diff_matrix.array() * Def_dup4.array()).sum();
			grad_cof(11) = (norm_diff_matrix.array() * Def_dup5.array()).sum();
			grad_cof = grad_cof * (-2.0f * std_ref);


#ifdef Mixed_acu
			Eigen::MatrixXd  delta_params = Fun * grad_cof;
#else
			Eigen::MatrixXf  delta_params = Fun * grad_cof;
#endif 
			params[15] = sqrt(delta_params(0) * delta_params(0)
				+ delta_params(1) * delta_params(1)
				+ delta_params(2) * delta_params(2) * window_R2
				+ delta_params(3) * delta_params(3) * window_R2
				+ delta_params(4) * delta_params(4) * window_R4
				+ delta_params(5) * delta_params(5) * window_R4
				+ delta_params(6) * delta_params(6) * window_R4
				+ delta_params(7) * delta_params(7) * window_R2
				+ delta_params(8) * delta_params(8) * window_R2
				+ delta_params(9) * delta_params(9) * window_R4
				+ delta_params(10) * delta_params(10) * window_R4
				+ delta_params(11) * delta_params(11) * window_R4);

			P_now(0, 0) = params[4] + 1;
			P_now(0, 1) = params[5];
			P_now(0, 2) = params[6] / 2;
			P_now(0, 3) = params[7];
			P_now(0, 4) = params[8] / 2;
			P_now(0, 5) = params[2];

			P_now(1, 0) = params[9];
			P_now(1, 1) = params[10] + 1;
			P_now(1, 2) = params[11] / 2;
			P_now(1, 3) = params[12];
			P_now(1, 4) = params[13] / 2;
			P_now(1, 5) = params[3];

			P_now(2, 0) = 2 * params[2] * (params[4] + 2);
			P_now(2, 1) = 2 * params[2] * params[5];
			P_now(2, 2) = params[4] * params[4]+ 4 * params[4] + params[2] * params[6] + 1;
			P_now(2, 3) = params[5] * (2 * params[4] + 4) + 2 * params[2] * params[7];
			P_now(2, 4) = params[5] * params[5] + params[2] * params[8];
			P_now(2, 5) = params[2] * params[2];

			P_now(3, 0) = 2 * params[3] + params[2] * params[9] + params[4] * params[3];
			P_now(3, 1) = 2 * params[2] + params[2] * params[10] + params[5] * params[3];
			P_now(3, 2) = params[9] * (params[4] + 2)  + params[6] * params[3] / 2 + params[2] * params[11] / 2;
			P_now(3, 3) = 2 * params[4] + 2 * params[10] + params[2] * params[12] + params[7] * params[3] + params[4] * params[10] + params[5] * params[9] + 1;
			P_now(3, 4) = (params[2] * params[13]) / 2 + (params[8] * params[3]) / 2 + params[5] * (params[10] + 2);
			P_now(3, 5) = params[2] * params[3];

			P_now(4, 0) = 2 * params[3] * params[9];
			P_now(4, 1) = 2 * params[3] * (params[10] + 2);
			P_now(4, 2) = params[9] * params[9] + params[3] * params[11];
			P_now(4, 3) = 2 * params[3] * params[12] + 2 * params[9] * (params[10] + 2);
			P_now(4, 4) = params[10] * params[10] + 4 * params[10] + params[3] * params[13] + 1;
			P_now(4, 5) = params[3] * params[3];

			P_now(5, 0) = 0;
			P_now(5, 1) = 0;
			P_now(5, 2) = 0;
			P_now(5, 3) = 0;
			P_now(5, 4) = 0;
			P_now(5, 5) = 1;

			P_delta(0, 0) = delta_params(2) + 1;
			P_delta(0, 1) = delta_params(3);
			P_delta(0, 2) = delta_params(4) / 2;
			P_delta(0, 3) = delta_params(5);
			P_delta(0, 4) = delta_params(6) / 2;
			P_delta(0, 5) = delta_params(0);

			P_delta(1, 0) = delta_params(7);
			P_delta(1, 1) = delta_params(8) + 1;
			P_delta(1, 2) = delta_params(9) / 2;
			P_delta(1, 3) = delta_params(10);
			P_delta(1, 4) = delta_params(11) / 2;
			P_delta(1, 5) = delta_params(1);

			P_delta(2, 0) = 2 * delta_params(0) * (delta_params(2) + 2);
			P_delta(2, 1) = 2 * delta_params(0) * delta_params(3);
			P_delta(2, 2) = delta_params(2) * delta_params(2) + 4 * delta_params(2) + delta_params(0) * delta_params(4) + 1;
			P_delta(2, 3) = delta_params(3) * (2 * delta_params(2) + 4) + 2 * delta_params(0) * delta_params(5);
			P_delta(2, 4) = delta_params(3) * delta_params(3) + delta_params(0) * delta_params(6);
			P_delta(2, 5) = delta_params(0) * delta_params(0);

			P_delta(3, 0) = 2 * delta_params(1) + delta_params(0) * delta_params(7) + delta_params(2) * delta_params(1);
			P_delta(3, 1) = 2 * delta_params(0) + delta_params(0) * delta_params(8) + delta_params(3) * delta_params(1);

			P_delta(3, 2) = delta_params(7) * (delta_params(2) + 2) + delta_params(4) * delta_params(1) / 2 + delta_params(0) * delta_params(9) / 2;
			P_delta(3, 3) = 2 * delta_params(2) + 2 * delta_params(8) + delta_params(0) * delta_params(10) + delta_params(5) * delta_params(1) + delta_params(2) * delta_params(8) + delta_params(3) * delta_params(7) + 1;
			P_delta(3, 4) = (delta_params(0) * delta_params(11)) / 2 + (delta_params(6) * delta_params(1)) / 2 + delta_params(3) * (delta_params(8) + 2);
			P_delta(3, 5) = delta_params(0) * delta_params(1);

			P_delta(4, 0) = 2 * delta_params(1) * delta_params(7);
			P_delta(4, 1) = 2 * delta_params(1) * (delta_params(8) + 2);
			P_delta(4, 2) = delta_params(7) * delta_params(7) + delta_params(1) * delta_params(9);
			P_delta(4, 3) = 2 * delta_params(1) * delta_params(10) + 2 * delta_params(7) * (delta_params(8) + 2);
			P_delta(4, 4) = delta_params(8) * delta_params(8) + 4 * delta_params(8) + delta_params(1) * delta_params(11) + 1;
			P_delta(4, 5) = delta_params(1) * delta_params(1);
			P_delta(5, 0) = 0;
			P_delta(5, 1) = 0;
			P_delta(5, 2) = 0;
			P_delta(5, 3) = 0;
			P_delta(5, 4) = 0;
			P_delta(5, 5) = 1;

			X_now = P_now * P_delta.inverse();

			params[2] = X_now(0, 5);
			params[3] = X_now(1, 5);
			params[4] = X_now(0, 0) - 1;
			params[5] = X_now(0, 1);
			params[6] = X_now(0, 2) * 2;
			params[7] = X_now(0, 3);
			params[8] = X_now(0, 4) * 2;

			params[9] = X_now(1, 0);
			params[10] = X_now(1, 1) - 1;
			params[11] = X_now(1, 2) * 2;
			params[12] = X_now(1, 3);
			params[13] = X_now(1, 4) * 2;
		}
		if (success)
		{
			float sum_mm = (Diff_std.array() * sub_diff_matrix.array()).sum();
			float sum_r = Diff_std.array().square().sum();
			float sum_c = sub_diff_matrix.array().square().sum();
			if (sum_r * sum_c != 0)
			{
				float ncc = sum_mm / sqrt(sum_r * sum_c);
				if (ncc > Min_corr)
				{
					Result_Image->at_result(ii, jj).Cur_pixel.x = ii + params[2];
					Result_Image->at_result(ii, jj).Cur_pixel.y = jj + params[3];
					Result_Image->at_result(ii, jj).Displace_pixel.x = params[2];
					Result_Image->at_result(ii, jj).Displace_pixel.y = params[3];
					Result_Image->at_result(ii, jj).dvdp1 = params[4];
					Result_Image->at_result(ii, jj).dvdp2 = params[5];
					Result_Image->at_result(ii, jj).dvdp3 = params[6];
					Result_Image->at_result(ii, jj).dvdp4 = params[7];
					Result_Image->at_result(ii, jj).dvdp5 = params[8];
					Result_Image->at_result(ii, jj).dudp1 = params[9];
					Result_Image->at_result(ii, jj).dudp2 = params[10];
					Result_Image->at_result(ii, jj).dudp3 = params[11];
					Result_Image->at_result(ii, jj).dudp4 = params[12];
					Result_Image->at_result(ii, jj).dudp5 = params[13];
					Result_Image->at_result(ii, jj).C_LS = params[14];
					Result_Image->at_result(ii, jj).NCC = ncc;
					Result_Image->at_result(ii, jj).grad = params[15];
					Result_Image->at_result(ii, jj).iter = iter_now;
					Result_Image->at_result(ii, jj).C_LS_ABS = sqrt(params[14] / Num_weight);
					Result_Image->at_result(ii, jj).valid = true;
				}
				else
				{
					Result_Image->at_result(ii, jj).NCC = ncc;
					Result_Image->at_result(ii, jj).error_type = DIC_failed_type::Out_of_icgn_error;
				}
			}
			else
			{
				Result_Image->at_result(ii, jj).error_type = DIC_failed_type::No_texture;
			}
		}
		else
		{
			Result_Image->at_result(ii, jj).error_type = DIC_failed_type::Out_of_borded;
		}
	}


	void DIC_algorithm::calculation_icgn_pixel2_point(Image2D* Ref_Image, Image2D* Cur_Image, DIC_Result_2D_struct_point* Result_Image
		, int point_x, int point_y, const Eigen::MatrixXf& Cross_matrix, const int& Num_weight,
		int window_R, int search_R, float Min_corr, float Min_error
		, Eigen::MatrixXf& New_cur_matrix, Eigen::MatrixXf& Diff_std, Eigen::MatrixXf& Def_du, Eigen::MatrixXf& Def_dv
		, Eigen::MatrixXf& Def_dup1, Eigen::MatrixXf& Def_dup2, Eigen::MatrixXf& Def_dup3, Eigen::MatrixXf& Def_dup4, Eigen::MatrixXf& Def_dup5
		, Eigen::MatrixXf& Def_dvp1, Eigen::MatrixXf& Def_dvp2, Eigen::MatrixXf& Def_dvp3, Eigen::MatrixXf& Def_dvp4, Eigen::MatrixXf& Def_dvp5
		, Eigen::MatrixXf& norm_diff_matrix, Eigen::MatrixXf& sub_diff_matrix
		, Eigen::MatrixXf& delta_x_matrix, Eigen::MatrixXf& delta_y_matrix
		, float stop_g, int max_iter,
		Window_Cross_type cross, Interpolation_method interp)

	{
		int ii = point_x;
		int jj = point_y;
		if (!(Ref_Image->hess_mat.at_hess2_valid(ii, jj) && Ref_Image->hess_mat.at_hess2(ii, jj).valid))
		{
			return;
		}
		Result_Image->valid = false;
		float params[16] = { (float)ii, (float)jj,
							Result_Image->Displace_pixel.x, Result_Image->Displace_pixel.y
							, Result_Image->dvdp1, Result_Image->dvdp2, Result_Image->dvdp3, Result_Image->dvdp4, Result_Image->dvdp5,
							Result_Image->dudp1, Result_Image->dudp2, Result_Image->dudp3, Result_Image->dudp4, Result_Image->dudp5
							, 0, std::numeric_limits<float>::max() };

		int iter_now = 0;
		bool success = true;
		float F[6];
		float V[6];

		float mean_value = 0;
		float dev_value = 0;



		InterpFunction interpolate;
		switch (interp) {
		case Neareast_Interpolation:
			interpolate = NearestInterpolation;
			break;
		case Liner_Interpolation:
			interpolate = LinearInterpolation;
			break;
		case Cubic_Interpolation:
			interpolate = CubicInterpolation;
			break;
		case Quintic_Interpolation:
			interpolate = QuinticInterpolation;
			break;
		default:
			interpolate = CubicInterpolation;
			break;
		}

		float mean_ref = Ref_Image->hess_mat.at_hess2(ii, jj).mean_val;
		float std_ref = Ref_Image->hess_mat.at_hess2(ii, jj).dev_val;
		auto Fun = Ref_Image->hess_mat.at_hess2(ii, jj).Hess_mat_inv;

		Diff_std = Ref_Image->eg_mat.block(ii - window_R, jj - window_R, window_R * 2 + 1, window_R * 2 + 1);
		for (int pp = (ii - window_R); pp < (ii + window_R + 1); pp++)
		{
			int index_x = pp - ii + window_R;
			float delta_x = pp - ii;
			for (int qq = (jj - window_R); qq < (jj + window_R + 1); qq++)
			{
				int index_y = qq - jj + window_R;
				float delta_y = qq - jj;
				if (Cross_matrix(index_x, index_y))
				{
					Def_dv(index_x, index_y) = Ref_Image->interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 0);
					Def_du(index_x, index_y) = Ref_Image->interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 1);
				}
			}
		}

		Diff_std = (Diff_std.array() - mean_ref) * std_ref;
		Def_dvp1 = Def_dv.array() * delta_x_matrix.array();
		Def_dvp2 = Def_dv.array() * delta_y_matrix.array();
		Def_dvp3 = Def_dvp1.array() * delta_x_matrix.array() * 0.5;
		Def_dvp4 = Def_dvp1.array() * delta_y_matrix.array();
		Def_dvp5 = Def_dvp2.array() * delta_y_matrix.array() * 0.5;
		Def_dup1 = Def_du.array() * delta_x_matrix.array();
		Def_dup2 = Def_du.array() * delta_y_matrix.array();
		Def_dup3 = Def_dup1.array() * delta_x_matrix.array() * 0.5;
		Def_dup4 = Def_dup1.array() * delta_y_matrix.array();
		Def_dup5 = Def_dup2.array() * delta_y_matrix.array() * 0.5;

#ifdef Mixed_acu
		Eigen::MatrixXd grad_cof = Eigen::MatrixXd::Zero(12, 1);
#else
		Eigen::MatrixXf grad_cof = Eigen::MatrixXf::Zero(12, 1);
#endif 
		float tran_x_temp;
		float tran_y_temp;
		int index_x;
		float delta_x;
		int index_y;
		float delta_y;
		int tran_x_floor;
		int tran_y_floor;
		float tran_x;
		float tran_y;
		float tran_x_delta;
		float tran_y_delta;
		int window_2R1 = window_R * 2 + 1;
		int row_end = Cur_Image->eg_mat.rows() - 3;
		int col_end = Cur_Image->eg_mat.cols() - 3;
		bool use_round = (interp == Neareast_Interpolation);
		Eigen::MatrixXf P_now = Eigen::MatrixXf::Zero(6, 6);
		Eigen::MatrixXf P_delta = Eigen::MatrixXf::Zero(6, 6);
		float window_R2 = window_R * window_R;
		float window_R4 = window_R2 * window_R2;
		Eigen::MatrixXf X_now = Eigen::MatrixXf::Zero(6, 6);
		while ((iter_now++) < max_iter && params[15] > stop_g && success)
		{
			dev_value = 0;
			for (int pp = (ii - window_R); pp < (ii + window_R + 1); pp++)
			{
				if (!success)
				{
					break;
				}
				index_x = pp - ii + window_R;
				delta_x = pp - ii;
				tran_x_temp = pp + params[2] + params[4] * delta_x + params[6] * delta_x * delta_x * 0.5;
				tran_y_temp = params[3] + params[9] * delta_x + params[11] * delta_x * delta_x * 0.5;
				for (int qq = (jj - window_R); qq < (jj + window_R + 1); qq++)
				{
					index_y = qq - jj + window_R;
					if (Cross_matrix(index_x, index_y))
					{
						delta_y = qq - jj;
						tran_x = tran_x_temp + params[5] * delta_y + params[7] * delta_x * delta_y + params[8] * delta_y * delta_y * 0.5;
						tran_y = qq + tran_y_temp + params[10] * delta_y + params[12] * delta_x * delta_y + params[13] * delta_y * delta_y * 0.5;

						tran_x_floor = use_round ? round(tran_x) : floor(tran_x);
						tran_y_floor = use_round ? round(tran_y) : floor(tran_y);
						tran_x_delta = tran_x - (float)tran_x_floor;
						tran_y_delta = tran_y - (float)tran_y_floor;
						if (tran_x_floor < 2 || tran_y_floor < 2 ||
							tran_x_floor >= row_end || tran_y_floor >= col_end)
						{
							success = false;
							break;
						}

						New_cur_matrix(index_x, index_y) = interpolate(Cur_Image, tran_x_floor, tran_y_floor, tran_x_delta, tran_y_delta);
					}
					else
					{
						New_cur_matrix(index_x, index_y) = 0;
					}
				}
			}
			mean_value = New_cur_matrix.sum() / (float)Num_weight;
			for (int pp = 0; pp < window_2R1; ++pp)
			{
				for (int qq = 0; qq < window_2R1; ++qq)
				{
					if (!Cross_matrix(pp, qq))
					{
						New_cur_matrix(pp, qq) = mean_value;
					}
				}
			}
			sub_diff_matrix = New_cur_matrix.array() - mean_value;
			dev_value = (sub_diff_matrix.array().square()).sum();
			dev_value = sqrt(dev_value);
			if (std::abs(dev_value) >= std::numeric_limits<float>::epsilon())
			{
				dev_value = 1 / dev_value;
			}
			else
			{
				success = false;
				break;
			}
			params[14] = 0;

			sub_diff_matrix = sub_diff_matrix * dev_value;
			norm_diff_matrix = Diff_std - sub_diff_matrix;
			params[14] = (norm_diff_matrix.array().square()).sum();
			grad_cof(0) = (norm_diff_matrix.array() * Def_dv.array()).sum();
			grad_cof(1) = (norm_diff_matrix.array() * Def_du.array()).sum();
			grad_cof(2) = (norm_diff_matrix.array() * Def_dvp1.array()).sum();
			grad_cof(3) = (norm_diff_matrix.array() * Def_dvp2.array()).sum();
			grad_cof(4) = (norm_diff_matrix.array() * Def_dvp3.array()).sum();
			grad_cof(5) = (norm_diff_matrix.array() * Def_dvp4.array()).sum();
			grad_cof(6) = (norm_diff_matrix.array() * Def_dvp5.array()).sum();
			grad_cof(7) = (norm_diff_matrix.array() * Def_dup1.array()).sum();
			grad_cof(8) = (norm_diff_matrix.array() * Def_dup2.array()).sum();
			grad_cof(9) = (norm_diff_matrix.array() * Def_dup3.array()).sum();
			grad_cof(10) = (norm_diff_matrix.array() * Def_dup4.array()).sum();
			grad_cof(11) = (norm_diff_matrix.array() * Def_dup5.array()).sum();
			grad_cof = grad_cof * (-2.0f * std_ref);


#ifdef Mixed_acu
			Eigen::MatrixXd  delta_params = Fun * grad_cof;
#else
			Eigen::MatrixXf  delta_params = Fun * grad_cof;
#endif 
			params[15] = sqrt(delta_params(0) * delta_params(0)
				+ delta_params(1) * delta_params(1)
				+ delta_params(2) * delta_params(2) * window_R2
				+ delta_params(3) * delta_params(3) * window_R2
				+ delta_params(4) * delta_params(4) * window_R4
				+ delta_params(5) * delta_params(5) * window_R4
				+ delta_params(6) * delta_params(6) * window_R4
				+ delta_params(7) * delta_params(7) * window_R2
				+ delta_params(8) * delta_params(8) * window_R2
				+ delta_params(9) * delta_params(9) * window_R4
				+ delta_params(10) * delta_params(10) * window_R4
				+ delta_params(11) * delta_params(11) * window_R4);

			P_now(0, 0) = params[4] + 1;
			P_now(0, 1) = params[5];
			P_now(0, 2) = params[6] / 2;
			P_now(0, 3) = params[7];
			P_now(0, 4) = params[8] / 2;
			P_now(0, 5) = params[2];

			P_now(1, 0) = params[9];
			P_now(1, 1) = params[10] + 1;
			P_now(1, 2) = params[11] / 2;
			P_now(1, 3) = params[12];
			P_now(1, 4) = params[13] / 2;
			P_now(1, 5) = params[3];

			P_now(2, 0) = 2 * params[2] * (params[4] + 2);
			P_now(2, 1) = 2 * params[2] * params[5];
			P_now(2, 2) = params[4] * params[4] + 4 * params[4] + params[2] * params[6] + 1;
			P_now(2, 3) = params[5] * (2 * params[4] + 4) + 2 * params[2] * params[7];
			P_now(2, 4) = params[5] * params[5] + params[2] * params[8];
			P_now(2, 5) = params[2] * params[2];

			P_now(3, 0) = 2 * params[3] + params[2] * params[9] + params[4] * params[3];
			P_now(3, 1) = 2 * params[2] + params[2] * params[10] + params[5] * params[3];
			P_now(3, 2) = params[9] * (params[4] + 2) + params[6] * params[3] / 2 + params[2] * params[11] / 2;
			P_now(3, 3) = 2 * params[4] + 2 * params[10] + params[2] * params[12] + params[7] * params[3] + params[4] * params[10] + params[5] * params[9] + 1;
			P_now(3, 4) = (params[2] * params[13]) / 2 + (params[8] * params[3]) / 2 + params[5] * (params[10] + 2);
			P_now(3, 5) = params[2] * params[3];

			P_now(4, 0) = 2 * params[3] * params[9];
			P_now(4, 1) = 2 * params[3] * (params[10] + 2);
			P_now(4, 2) = params[9] * params[9] + params[3] * params[11];
			P_now(4, 3) = 2 * params[3] * params[12] + 2 * params[9] * (params[10] + 2);
			P_now(4, 4) = params[10] * params[10] + 4 * params[10] + params[3] * params[13] + 1;
			P_now(4, 5) = params[3] * params[3];

			P_now(5, 0) = 0;
			P_now(5, 1) = 0;
			P_now(5, 2) = 0;
			P_now(5, 3) = 0;
			P_now(5, 4) = 0;
			P_now(5, 5) = 1;

			P_delta(0, 0) = delta_params(2) + 1;
			P_delta(0, 1) = delta_params(3);
			P_delta(0, 2) = delta_params(4) / 2;
			P_delta(0, 3) = delta_params(5);
			P_delta(0, 4) = delta_params(6) / 2;
			P_delta(0, 5) = delta_params(0);

			P_delta(1, 0) = delta_params(7);
			P_delta(1, 1) = delta_params(8) + 1;
			P_delta(1, 2) = delta_params(9) / 2;
			P_delta(1, 3) = delta_params(10);
			P_delta(1, 4) = delta_params(11) / 2;
			P_delta(1, 5) = delta_params(1);

			P_delta(2, 0) = 2 * delta_params(0) * (delta_params(2) + 2);
			P_delta(2, 1) = 2 * delta_params(0) * delta_params(3);
			P_delta(2, 2) = delta_params(2) * delta_params(2) + 4 * delta_params(2) + delta_params(0) * delta_params(4) + 1;
			P_delta(2, 3) = delta_params(3) * (2 * delta_params(2) + 4) + 2 * delta_params(0) * delta_params(5);
			P_delta(2, 4) = delta_params(3) * delta_params(3) + delta_params(0) * delta_params(6);
			P_delta(2, 5) = delta_params(0) * delta_params(0);

			P_delta(3, 0) = 2 * delta_params(1) + delta_params(0) * delta_params(7) + delta_params(2) * delta_params(1);
			P_delta(3, 1) = 2 * delta_params(0) + delta_params(0) * delta_params(8) + delta_params(3) * delta_params(1);

			P_delta(3, 2) = delta_params(7) * (delta_params(2) + 2) + delta_params(4) * delta_params(1) / 2 + delta_params(0) * delta_params(9) / 2;
			P_delta(3, 3) = 2 * delta_params(2) + 2 * delta_params(8) + delta_params(0) * delta_params(10) + delta_params(5) * delta_params(1) + delta_params(2) * delta_params(8) + delta_params(3) * delta_params(7) + 1;
			P_delta(3, 4) = (delta_params(0) * delta_params(11)) / 2 + (delta_params(6) * delta_params(1)) / 2 + delta_params(3) * (delta_params(8) + 2);
			P_delta(3, 5) = delta_params(0) * delta_params(1);

			P_delta(4, 0) = 2 * delta_params(1) * delta_params(7);
			P_delta(4, 1) = 2 * delta_params(1) * (delta_params(8) + 2);
			P_delta(4, 2) = delta_params(7) * delta_params(7) + delta_params(1) * delta_params(9);
			P_delta(4, 3) = 2 * delta_params(1) * delta_params(10) + 2 * delta_params(7) * (delta_params(8) + 2);
			P_delta(4, 4) = delta_params(8) * delta_params(8) + 4 * delta_params(8) + delta_params(1) * delta_params(11) + 1;
			P_delta(4, 5) = delta_params(1) * delta_params(1);
			P_delta(5, 0) = 0;
			P_delta(5, 1) = 0;
			P_delta(5, 2) = 0;
			P_delta(5, 3) = 0;
			P_delta(5, 4) = 0;
			P_delta(5, 5) = 1;

			X_now = P_now * P_delta.inverse();

			params[2] = X_now(0, 5);
			params[3] = X_now(1, 5);
			params[4] = X_now(0, 0) - 1;
			params[5] = X_now(0, 1);
			params[6] = X_now(0, 2) * 2;
			params[7] = X_now(0, 3);
			params[8] = X_now(0, 4) * 2;

			params[9] = X_now(1, 0);
			params[10] = X_now(1, 1) - 1;
			params[11] = X_now(1, 2) * 2;
			params[12] = X_now(1, 3);
			params[13] = X_now(1, 4) * 2;
		}
		if (success)
		{
			float sum_mm = (Diff_std.array() * sub_diff_matrix.array()).sum();
			float sum_r = Diff_std.array().square().sum();
			float sum_c = sub_diff_matrix.array().square().sum();
			if (sum_r * sum_c != 0)
			{
				float ncc = sum_mm / sqrt(sum_r * sum_c);
				if (ncc > Min_corr)
				{
					Result_Image->Cur_pixel.x = ii + params[2];
					Result_Image->Cur_pixel.y = jj + params[3];
					Result_Image->Displace_pixel.x = params[2];
					Result_Image->Displace_pixel.y = params[3];
					Result_Image->dvdp1 = params[4];
					Result_Image->dvdp2 = params[5];
					Result_Image->dvdp3 = params[6];
					Result_Image->dvdp4 = params[7];
					Result_Image->dvdp5 = params[8];
					Result_Image->dudp1 = params[9];
					Result_Image->dudp2 = params[10];
					Result_Image->dudp3 = params[11];
					Result_Image->dudp4 = params[12];
					Result_Image->dudp5 = params[13];
					Result_Image->NCC = ncc;
					Result_Image->valid = true;
				}
				else
				{
					Result_Image->NCC = ncc;
					Result_Image->valid = false;
				}
			}
			else
			{
				Result_Image->valid = false;
			}
		}
		else
		{
			Result_Image->valid = false;
		}
	}

	void DIC_algorithm::calculation_icgn_pixel_guess(Image2D* Ref_Image, Image2D* Cur_Image
		, DIC_Result_2D_struct* Result_Image, int point_x, int point_y
		, Eigen::MatrixXf Cross_matrix, int Num_weight,
		int window_R, int search_R, float Min_corr, float Min_error, float stop_g, int max_iter,
		Window_Cross_type cross, Interpolation_method interp)
	{
		int ii = point_x;
		int jj = point_y;
		Result_Image->valid = false;
		if (!(Ref_Image->hess_mat.at_hess_valid(ii, jj) && Ref_Image->hess_mat.at_hess(ii, jj).valid))
		{
			return;
		}
		float params[10] = { (float)ii, (float)jj,
							Result_Image->Displace_pixel.x, Result_Image->Displace_pixel.y
							, Result_Image->dvdp1, Result_Image->dvdp2,
							Result_Image->dudp1, Result_Image->dudp2, 0, std::numeric_limits<float>::max() };
		int iter_now = 0;
		bool success = true;

		Eigen::MatrixXf New_cur_matrix = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf Def_du = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf Def_dv = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf Def_dup1 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf Def_dup2 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf Def_dvp1 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf Def_dvp2 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);

		for (int pp = (ii - window_R); pp < (ii + window_R + 1); pp++)
		{
			int index_x = pp - ii + window_R;
			float delta_x = pp - ii;
			for (int qq = (jj - window_R); qq < (jj + window_R + 1); qq++)
			{
				int index_y = qq - jj + window_R;
				float delta_y = qq - jj;
				Def_dv(index_x, index_y) = Ref_Image->interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 0);
				Def_du(index_x, index_y) = Ref_Image->interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 1);
				Def_dvp1(index_x, index_y) = Def_dv(index_x, index_y) * delta_x;
				Def_dvp2(index_x, index_y) = Def_dv(index_x, index_y) * delta_y;
				Def_dup1(index_x, index_y) = Def_du(index_x, index_y) * delta_x;
				Def_dup2(index_x, index_y) = Def_du(index_x, index_y) * delta_y;
			}
		}
		float mean_value;
		float dev_value;
		float mean_ref = Ref_Image->hess_mat.at_hess(ii, jj).mean_val;
		float std_ref = Ref_Image->hess_mat.at_hess(ii, jj).dev_val;
		auto Fun = Ref_Image->hess_mat.at_hess(ii, jj).Hess_mat_inv;

		InterpFunction interpolate;
		switch (interp) {
		case Neareast_Interpolation:
			interpolate = NearestInterpolation;
			break;
		case Liner_Interpolation:
			interpolate = LinearInterpolation;
			break;
		case Cubic_Interpolation:
			interpolate = CubicInterpolation;
			break;
		case Quintic_Interpolation:
			interpolate = QuinticInterpolation;
			break;
		default:
			interpolate = CubicInterpolation;
			break;
		}

		while ((iter_now++) < max_iter && params[9] > stop_g && success)
		{
			mean_value = 0;
			dev_value = 0;
			for (int pp = (ii - window_R); pp < (ii + window_R + 1); pp++)
			{
				if (!success)
				{
					break;
				}
				int index_x = pp - ii + window_R;
				float delta_x = pp - ii;
				for (int qq = (jj - window_R); qq < (jj + window_R + 1); qq++)
				{
					int index_y = qq - jj + window_R;
					float delta_y = qq - jj;
					if (Cross_matrix(index_x, index_y))
					{
						float tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
						float tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

						int tran_x_floor;
						int tran_y_floor;
						switch (interp)
						{
						case Neareast_Interpolation:
						{
							tran_x_floor = round(tran_x);
							tran_y_floor = round(tran_y);
							break;
						}
						default:
						{
							tran_x_floor = floor(tran_x);
							tran_y_floor = floor(tran_y);
							break;
						}
						}
						float tran_x_delta = tran_x - (float)tran_x_floor;
						float tran_y_delta = tran_y - (float)tran_y_floor;
						if (tran_x_floor < 2 || tran_y_floor < 2 ||
							tran_x_floor >= (Cur_Image->eg_mat.rows() - 3) || tran_y_floor >= (Cur_Image->eg_mat.cols() - 3))
						{
							success = false;
							break;
						}

						New_cur_matrix(index_x, index_y) = interpolate(Cur_Image, tran_x_floor, tran_y_floor, tran_x_delta, tran_y_delta);
					}
					else
					{
						New_cur_matrix(index_x, index_y) = 0;
					}
				}
			}
			mean_value = New_cur_matrix.sum() / (float)Num_weight;
			for (int pp = (ii - window_R); pp < (ii + window_R + 1); ++pp)
			{
				for (int qq = (jj - window_R); qq < (jj + window_R + 1); ++qq)
				{
					int index_x = pp - ii + window_R;
					int index_y = qq - jj + window_R;
					if (Cross_matrix(index_x, index_y))
					{
						float diff = New_cur_matrix(index_x, index_y) - mean_value;
						dev_value += diff * diff;
					}
				}
			}
			dev_value = sqrt(dev_value);
			if (std::abs(dev_value) >= std::numeric_limits<float>::epsilon())
			{
				dev_value = 1 / dev_value;
			}
			else
			{
				success = false;
				break;
			}

#ifdef Mixed_acu
			Eigen::MatrixXd grad_cof = Eigen::MatrixXd::Zero(6, 1);
#else
			Eigen::MatrixXf grad_cof = Eigen::MatrixXf::Zero(6, 1);
#endif 

			params[8] = 0;
			for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
			{
				int index_x = pp - ii + window_R;
				for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
				{
					int index_y = qq - jj + window_R;
					if (Cross_matrix(index_x, index_y))
					{
						float norm_diff = (Ref_Image->eg_mat(pp, qq) - mean_ref)
							* std_ref
							- (New_cur_matrix(index_x, index_y) - mean_value) * dev_value;
						grad_cof(0) += norm_diff * Def_dv(index_x, index_y);
						grad_cof(1) += norm_diff * Def_du(index_x, index_y);
						grad_cof(2) += norm_diff * Def_dvp1(index_x, index_y);
						grad_cof(3) += norm_diff * Def_dvp2(index_x, index_y);
						grad_cof(4) += norm_diff * Def_dup1(index_x, index_y);
						grad_cof(5) += norm_diff * Def_dup2(index_x, index_y);
						params[8] += norm_diff * norm_diff;
					}
				}
			}
			grad_cof = grad_cof * (-2.0f * std_ref);
#ifdef Mixed_acu
			Eigen::MatrixXd  delta_params = Fun * grad_cof;
#else
			Eigen::MatrixXf  delta_params = Fun * grad_cof;
#endif 
			float window_R2 = window_R * window_R;
			float window_R4 = window_R2 * window_R2;
			params[9] = sqrt(delta_params(0) * delta_params(0) + delta_params(1) * delta_params(1) + delta_params(2) * delta_params(2) * window_R2
				+ delta_params(3) * delta_params(3) * window_R2 + delta_params(4) * delta_params(4) * window_R2 + delta_params(5) * delta_params(5) * window_R2);
			float denominator = delta_params(5) + delta_params(2) + delta_params(5) * delta_params(2) - delta_params(4) * delta_params(3) + 1;
			if (!(std::abs(denominator) >= std::numeric_limits<float>::epsilon()))
			{
				success = false;
				break;
			}
			float add_v = params[2];
			float add_u = params[3];
			float add_dvp1 = params[4];
			float add_dvp2 = params[5];
			float add_dup1 = params[6];
			float add_dup2 = params[7];
			params[2] = add_v - ((add_dvp1 + 1) * (delta_params(0) * (1 + delta_params(5)) - delta_params(1) * delta_params(3)) +
				add_dvp2 * (delta_params(1) * (1 + delta_params(2)) - delta_params(0) * delta_params(4))) / denominator;
			params[3] = add_u - ((add_dup2 + 1) * (delta_params(1) * (1 + delta_params(2)) - delta_params(0) * delta_params(4)) +
				add_dup1 * (delta_params(0) * (1 + delta_params(5)) - delta_params(1) * delta_params(3))) / denominator;
			params[4] = ((delta_params(5) + 1) * (add_dvp1 + 1) - delta_params(4) * add_dvp2) / denominator - 1;
			params[5] = (add_dvp2 * (delta_params(2) + 1) - delta_params(3) * (add_dvp1 + 1)) / denominator;
			params[6] = (add_dup1 * (delta_params(5) + 1) - delta_params(4) * (add_dup2 + 1)) / denominator;
			params[7] = ((delta_params(2) + 1) * (add_dup2 + 1) - delta_params(3) * add_dup1) / denominator - 1;

		}
		if (success)
		{
			float sum_mm = 0;
			float sum_r = 0;
			float sum_c = 0;
			for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
			{
				int index_x = pp - ii + window_R;
				float delta_x = pp - ii;
				for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
				{
					int index_y = qq - jj + window_R;
					float delta_y = qq - jj;
					if (Cross_matrix(index_x, index_y))
					{
						float sub_ref = Ref_Image->eg_mat(pp, qq) - mean_ref;
						float sub_cur = New_cur_matrix(index_x, index_y) - mean_value;
						sum_mm += sub_ref * sub_cur;
						sum_r += sub_ref * sub_ref;
						sum_c += sub_cur * sub_cur;
					}
				}
			}
			if (sum_r * sum_c != 0)
			{
				float ncc = sum_mm / sqrt(sum_r * sum_c);
				if (ncc > Min_corr)
				{
					Result_Image->Cur_pixel.x = ii + params[2];
					Result_Image->Cur_pixel.y = jj + params[3];
					Result_Image->Displace_pixel.x = params[2];
					Result_Image->Displace_pixel.y = params[3];
					Result_Image->dvdp1 = params[4];
					Result_Image->dvdp2 = params[5];
					Result_Image->dudp1 = params[6];
					Result_Image->dudp2 = params[7];
					Result_Image->C_LS = params[8];
					Result_Image->NCC = ncc;
					Result_Image->grad = params[9];
					Result_Image->iter = iter_now;
					Result_Image->C_LS_ABS = sqrt(params[8] / Num_weight);
					Result_Image->valid = true;
				}
				else
				{
					Result_Image->NCC = ncc;
					Result_Image->error_type = DIC_failed_type::Out_of_icgn_error;
				}
			}
			else
			{
				Result_Image->error_type = DIC_failed_type::No_texture;
			}
		}
		else
		{
			Result_Image->error_type = DIC_failed_type::Out_of_borded;
		}
	}

	void DIC_algorithm::calculation_icgn_pixel2_guess(Image2D* Ref_Image, Image2D* Cur_Image, DIC_Result_2D_struct* Result_Image, int point_x, int point_y
		, Eigen::MatrixXf Cross_matrix, int Num_weight,
		int window_R, int search_R, float Min_corr, float Min_error, float stop_g, int max_iter,
		Window_Cross_type cross, Interpolation_method interp)
	{
		int ii = point_x;
		int jj = point_y;
		Result_Image->valid = false;
		if (!(Ref_Image->hess_mat.at_hess2_valid(ii, jj) && Ref_Image->hess_mat.at_hess2(ii, jj).valid))
		{
			return;
		}
		float params[16] = { (float)ii, (float)jj,
							Result_Image->Displace_pixel.x, Result_Image->Displace_pixel.y
							, Result_Image->dvdp1, Result_Image->dvdp2, Result_Image->dvdp3, Result_Image->dvdp4, Result_Image->dvdp5,
							Result_Image->dudp1, Result_Image->dudp2, Result_Image->dudp3, Result_Image->dudp4, Result_Image->dudp5
							, 0, std::numeric_limits<float>::max() };
		int iter_now = 0;
		bool success = true;
		float F[6];
		float V[6];

		Eigen::MatrixXf New_cur_matrix = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf Def_du = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf Def_dv = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf Def_dup1 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf Def_dup2 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf Def_dup3 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf Def_dup4 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf Def_dup5 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf Def_dvp1 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf Def_dvp2 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf Def_dvp3 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf Def_dvp4 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXf Def_dvp5 = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);

		float mean_value;
		float dev_value;

		float mean_ref = Ref_Image->hess_mat.at_hess2(ii, jj).mean_val;
		float std_ref = Ref_Image->hess_mat.at_hess2(ii, jj).dev_val;
		auto Fun = Ref_Image->hess_mat.at_hess2(ii, jj).Hess_mat_inv;

		InterpFunction interpolate;
		switch (interp) {
		case Neareast_Interpolation:
			interpolate = NearestInterpolation;
			break;
		case Liner_Interpolation:
			interpolate = LinearInterpolation;
			break;
		case Cubic_Interpolation:
			interpolate = CubicInterpolation;
			break;
		case Quintic_Interpolation:
			interpolate = QuinticInterpolation;
			break;
		default:
			interpolate = CubicInterpolation;
			break;
		}

		for (int pp = (ii - window_R); pp < (ii + window_R + 1); pp++)
		{
			int index_x = pp - ii + window_R;
			float delta_x = pp - ii;
			for (int qq = (jj - window_R); qq < (jj + window_R + 1); qq++)
			{
				int index_y = qq - jj + window_R;
				float delta_y = qq - jj;

				Def_dv(index_x, index_y) = Ref_Image->interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 0);
				Def_du(index_x, index_y) = Ref_Image->interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 1);
				Def_dvp1(index_x, index_y) = Def_dv(index_x, index_y) * delta_x;
				Def_dvp2(index_x, index_y) = Def_dv(index_x, index_y) * delta_y;
				Def_dvp3(index_x, index_y) = Def_dvp1(index_x, index_y) * delta_x * 0.5;
				Def_dvp4(index_x, index_y) = Def_dvp1(index_x, index_y) * delta_y;
				Def_dvp5(index_x, index_y) = Def_dvp2(index_x, index_y) * delta_y * 0.5;
				Def_dup1(index_x, index_y) = Def_du(index_x, index_y) * delta_x;
				Def_dup2(index_x, index_y) = Def_du(index_x, index_y) * delta_y;
				Def_dup3(index_x, index_y) = Def_dup1(index_x, index_y) * delta_x * 0.5;
				Def_dup4(index_x, index_y) = Def_dup1(index_x, index_y) * delta_y;
				Def_dup5(index_x, index_y) = Def_dup2(index_x, index_y) * delta_y * 0.5;
			}
		}
		while ((iter_now++) < max_iter && params[15] > stop_g && success)
		{
			mean_value = 0;
			dev_value = 0;
			for (int pp = (ii - window_R); pp < (ii + window_R + 1); pp++)
			{
				if (!success)
				{
					break;
				}
				int index_x = pp - ii + window_R;
				float delta_x = pp - ii;
				for (int qq = (jj - window_R); qq < (jj + window_R + 1); qq++)
				{
					int index_y = qq - jj + window_R;
					float delta_y = qq - jj;
					if (Cross_matrix(index_x, index_y))
					{
						float tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y + params[6] * delta_x * delta_x * 0.5 + params[7] * delta_x * delta_y + params[8] * delta_y * delta_y * 0.5;
						float tran_y = qq + params[3] + params[9] * delta_x + params[10] * delta_y + params[11] * delta_x * delta_x * 0.5 + params[12] * delta_x * delta_y + params[13] * delta_y * delta_y * 0.5;

						int tran_x_floor;
						int tran_y_floor;
						switch (interp)
						{
						case Neareast_Interpolation:
						{
							tran_x_floor = round(tran_x);
							tran_y_floor = round(tran_y);
							break;
						}
						default:
						{
							tran_x_floor = floor(tran_x);
							tran_y_floor = floor(tran_y);
							break;
						}
						}
						float tran_x_delta = tran_x - (float)tran_x_floor;
						float tran_y_delta = tran_y - (float)tran_y_floor;
						if (tran_x_floor < 2 || tran_y_floor < 2 ||
							tran_x_floor >= (Cur_Image->eg_mat.rows() - 3) || tran_y_floor >= (Cur_Image->eg_mat.cols() - 3))
						{
							success = false;
							break;
						}


						New_cur_matrix(index_x, index_y) = interpolate(Cur_Image, tran_x_floor, tran_y_floor, tran_x_delta, tran_y_delta);
						mean_value += New_cur_matrix(index_x, index_y);
					}
					else
					{
						New_cur_matrix(index_x, index_y) = 0;
					}
				}
			}
			mean_value = New_cur_matrix.sum() / (float)Num_weight;
			for (int pp = (ii - window_R); pp < (ii + window_R + 1); ++pp)
			{
				int index_x = pp - ii + window_R;
				for (int qq = (jj - window_R); qq < (jj + window_R + 1); ++qq)
				{
					int index_y = qq - jj + window_R;
					if (Cross_matrix(index_x, index_y))
					{
						float diff = New_cur_matrix(index_x, index_y) - mean_value;
						dev_value += diff * diff;
					}
				}
			}
			dev_value = sqrt(dev_value);
			if (std::abs(dev_value) >= std::numeric_limits<float>::epsilon())
			{
				dev_value = 1 / dev_value;
			}
			else
			{
				success = false;
				break;
			}
#ifdef Mixed_acu
			Eigen::MatrixXd grad_cof = Eigen::MatrixXd::Zero(12, 1);
#else
			Eigen::MatrixXf grad_cof = Eigen::MatrixXf::Zero(12, 1);
#endif 
			params[14] = 0;
			for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
			{
				for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
				{
					int index_x = pp - ii + window_R;
					int index_y = qq - jj + window_R;
					if (Cross_matrix(index_x, index_y))
					{
						float norm_diff = (Ref_Image->eg_mat(pp, qq) - mean_ref)
							* std_ref
							- (New_cur_matrix(index_x, index_y) - mean_value) * dev_value;
						grad_cof(0) += norm_diff * Def_dv(index_x, index_y);
						grad_cof(1) += norm_diff * Def_du(index_x, index_y);
						grad_cof(2) += norm_diff * Def_dvp1(index_x, index_y);
						grad_cof(3) += norm_diff * Def_dvp2(index_x, index_y);
						grad_cof(4) += norm_diff * Def_dvp3(index_x, index_y);
						grad_cof(5) += norm_diff * Def_dvp4(index_x, index_y);
						grad_cof(6) += norm_diff * Def_dvp5(index_x, index_y);
						grad_cof(7) += norm_diff * Def_dup1(index_x, index_y);
						grad_cof(8) += norm_diff * Def_dup2(index_x, index_y);
						grad_cof(9) += norm_diff * Def_dup3(index_x, index_y);
						grad_cof(10) += norm_diff * Def_dup4(index_x, index_y);
						grad_cof(11) += norm_diff * Def_dup5(index_x, index_y);
						params[14] += pow(norm_diff, 2);
					}
				}
			}

			grad_cof = grad_cof * (-2.0f * std_ref);
#ifdef Mixed_acu
			Eigen::MatrixXd  delta_params = Fun * grad_cof;
#else
			Eigen::MatrixXf  delta_params = Fun * grad_cof;
#endif 
			float window_R2 = window_R * window_R;
			float window_R4 = window_R2 * window_R2;
			params[15] = sqrt(delta_params(0) * delta_params(0)
				+ delta_params(1) * delta_params(1)
				+ delta_params(2) * delta_params(2) * window_R2
				+ delta_params(3) * delta_params(3) * window_R2
				+ delta_params(4) * delta_params(4) * window_R4
				+ delta_params(5) * delta_params(5) * window_R4
				+ delta_params(6) * delta_params(6) * window_R4
				+ delta_params(7) * delta_params(7) * window_R2
				+ delta_params(8) * delta_params(8) * window_R2
				+ delta_params(9) * delta_params(9) * window_R4
				+ delta_params(10) * delta_params(10) * window_R4
				+ delta_params(11) * delta_params(11) * window_R4);
			Eigen::MatrixXf P_now = Eigen::MatrixXf::Zero(6, 6);
			Eigen::MatrixXf P_delta = Eigen::MatrixXf::Zero(6, 6);

			P_now(0, 0) = params[4] + 1;
			P_now(0, 1) = params[5];
			P_now(0, 2) = params[6] / 2;
			P_now(0, 3) = params[7];
			P_now(0, 4) = params[8] / 2;
			P_now(0, 5) = params[2];

			P_now(1, 0) = params[9];
			P_now(1, 1) = params[10] + 1;
			P_now(1, 2) = params[11] / 2;
			P_now(1, 3) = params[12];
			P_now(1, 4) = params[13] / 2;
			P_now(1, 5) = params[3];

			P_now(2, 0) = 2 * params[2] * (params[4] + 2);
			P_now(2, 1) = 2 * params[2] * params[5];
			P_now(2, 2) = params[4] * params[4] + 4 * params[4] + params[2] * params[6] + 1;
			P_now(2, 3) = params[5] * (2 * params[4] + 4) + 2 * params[2] * params[7];
			P_now(2, 4) = params[5] * params[5] + params[2] * params[8];
			P_now(2, 5) = params[2] * params[2];

			P_now(3, 0) = 2 * params[3] + params[2] * params[9] + params[4] * params[3];
			P_now(3, 1) = 2 * params[2] + params[2] * params[10] + params[5] * params[3];
			P_now(3, 2) = params[9] * (params[4] + 2) + params[6] * params[3] / 2 + params[2] * params[11] / 2;
			P_now(3, 3) = 2 * params[4] + 2 * params[10] + params[2] * params[12] + params[7] * params[3] + params[4] * params[10] + params[5] * params[9] + 1;
			P_now(3, 4) = (params[2] * params[13]) / 2 + (params[8] * params[3]) / 2 + params[5] * (params[10] + 2);
			P_now(3, 5) = params[2] * params[3];

			P_now(4, 0) = 2 * params[3] * params[9];
			P_now(4, 1) = 2 * params[3] * (params[10] + 2);
			P_now(4, 2) = params[9] * params[9] + params[3] * params[11];
			P_now(4, 3) = 2 * params[3] * params[12] + 2 * params[9] * (params[10] + 2);
			P_now(4, 4) = params[10] * params[10] + 4 * params[10] + params[3] * params[13] + 1;
			P_now(4, 5) = params[3] * params[3];

			P_now(5, 0) = 0;
			P_now(5, 1) = 0;
			P_now(5, 2) = 0;
			P_now(5, 3) = 0;
			P_now(5, 4) = 0;
			P_now(5, 5) = 1;

			P_delta(0, 0) = delta_params(2) + 1;
			P_delta(0, 1) = delta_params(3);
			P_delta(0, 2) = delta_params(4) / 2;
			P_delta(0, 3) = delta_params(5);
			P_delta(0, 4) = delta_params(6) / 2;
			P_delta(0, 5) = delta_params(0);

			P_delta(1, 0) = delta_params(7);
			P_delta(1, 1) = delta_params(8) + 1;
			P_delta(1, 2) = delta_params(9) / 2;
			P_delta(1, 3) = delta_params(10);
			P_delta(1, 4) = delta_params(11) / 2;
			P_delta(1, 5) = delta_params(1);

			P_delta(2, 0) = 2 * delta_params(0) * (delta_params(2) + 2);
			P_delta(2, 1) = 2 * delta_params(0) * delta_params(3);
			P_delta(2, 2) = delta_params(2) * delta_params(2) + 4 * delta_params(2) + delta_params(0) * delta_params(4) + 1;
			P_delta(2, 3) = delta_params(3) * (2 * delta_params(2) + 4) + 2 * delta_params(0) * delta_params(5);
			P_delta(2, 4) = delta_params(3) * delta_params(3) + delta_params(0) * delta_params(6);
			P_delta(2, 5) = delta_params(0) * delta_params(0);

			P_delta(3, 0) = 2 * delta_params(1) + delta_params(0) * delta_params(7) + delta_params(2) * delta_params(1);
			P_delta(3, 1) = 2 * delta_params(0) + delta_params(0) * delta_params(8) + delta_params(3) * delta_params(1);

			P_delta(3, 2) = delta_params(7) * (delta_params(2) + 2) + delta_params(4) * delta_params(1) / 2 + delta_params(0) * delta_params(9) / 2;
			P_delta(3, 3) = 2 * delta_params(2) + 2 * delta_params(8) + delta_params(0) * delta_params(10) + delta_params(5) * delta_params(1) + delta_params(2) * delta_params(8) + delta_params(3) * delta_params(7) + 1;
			P_delta(3, 4) = (delta_params(0) * delta_params(11)) / 2 + (delta_params(6) * delta_params(1)) / 2 + delta_params(3) * (delta_params(8) + 2);
			P_delta(3, 5) = delta_params(0) * delta_params(1);

			P_delta(4, 0) = 2 * delta_params(1) * delta_params(7);
			P_delta(4, 1) = 2 * delta_params(1) * (delta_params(8) + 2);
			P_delta(4, 2) = delta_params(7) * delta_params(7) + delta_params(1) * delta_params(9);
			P_delta(4, 3) = 2 * delta_params(1) * delta_params(10) + 2 * delta_params(7) * (delta_params(8) + 2);
			P_delta(4, 4) = delta_params(8) * delta_params(8) + 4 * delta_params(8) + delta_params(1) * delta_params(11) + 1;
			P_delta(4, 5) = delta_params(1) * delta_params(1);
			P_delta(5, 0) = 0;
			P_delta(5, 1) = 0;
			P_delta(5, 2) = 0;
			P_delta(5, 3) = 0;
			P_delta(5, 4) = 0;
			P_delta(5, 5) = 1;

			Eigen::MatrixXf X_now = Eigen::MatrixXf::Zero(6, 6);
			X_now = P_now * P_delta.inverse();

			params[2] = X_now(0, 5);
			params[3] = X_now(1, 5);
			params[4] = X_now(0, 0) - 1;
			params[5] = X_now(0, 1);
			params[6] = X_now(0, 2) * 2;
			params[7] = X_now(0, 3);
			params[8] = X_now(0, 4) * 2;

			params[9] = X_now(1, 0);
			params[10] = X_now(1, 1) - 1;
			params[11] = X_now(1, 2) * 2;
			params[12] = X_now(1, 3);
			params[13] = X_now(1, 4) * 2;
		}
		if (success)
		{
			float sum_mm = 0;
			float sum_r = 0;
			float sum_c = 0;
			for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
			{
				int index_x = pp - ii + window_R;
				float delta_x = pp - ii;
				for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
				{
					int index_y = qq - jj + window_R;
					float delta_y = qq - jj;
					if (Cross_matrix(index_x, index_y))
					{
						float sub_ref = Ref_Image->eg_mat(pp, qq) - mean_ref;
						float sub_cur = New_cur_matrix(index_x, index_y) - mean_value;
						sum_mm += sub_ref * sub_cur;
						sum_r += sub_ref * sub_ref;
						sum_c += sub_cur * sub_cur;
					}
				}
			}
			if (sum_r * sum_c != 0)
			{
				float ncc = sum_mm / sqrt(sum_r * sum_c);
				if (ncc > Min_corr)
				{
					Result_Image->Cur_pixel.x = ii + params[2];
					Result_Image->Cur_pixel.y = jj + params[3];
					Result_Image->Displace_pixel.x = params[2];
					Result_Image->Displace_pixel.y = params[3];
					Result_Image->dvdp1 = params[4];
					Result_Image->dvdp2 = params[5];
					Result_Image->dvdp3 = params[6];
					Result_Image->dvdp4 = params[7];
					Result_Image->dvdp5 = params[8];
					Result_Image->dudp1 = params[9];
					Result_Image->dudp2 = params[10];
					Result_Image->dudp3 = params[11];
					Result_Image->dudp4 = params[12];
					Result_Image->dudp5 = params[13];
					Result_Image->C_LS = params[14];
					Result_Image->NCC = ncc;
					Result_Image->grad = params[15];
					Result_Image->iter = iter_now;
					Result_Image->C_LS_ABS = sqrt(params[14] / Num_weight);
					Result_Image->valid = true;
				}
				else
				{
					Result_Image->NCC = ncc;
					Result_Image->error_type = DIC_failed_type::Out_of_icgn_error;
				}
			}
			else
			{
				Result_Image->error_type = DIC_failed_type::No_texture;
			}
		}
		else
		{
			Result_Image->error_type = DIC_failed_type::Out_of_borded;
		}
	}

	void DIC_algorithm::calculation_strain_pixel(Image2D_Result* Result_Image, Strain_method sm, int Strain_r, int Interval, int Interval_N)
	{
		int Search_R = Strain_r;
		Search_R = Search_R < 1 ? 1 : Search_R;

		// Parallelize the outer loops with OpenMP
	#pragma omp parallel for// collapse(2) schedule(dynamic)
		for (int ii = 0; ii < Result_Image->height; ii = ii + Interval * Interval_N)
		{
			for (int jj = 0; jj < Result_Image->width; jj = jj + Interval * Interval_N)
			{
				if (Result_Image->need_stop)
				{
					continue;
				}

				if (!(Result_Image->at_result_valid(ii, jj) != false && Result_Image->at_result(ii, jj).valid))
				{
					continue;
				}
				Eigen::MatrixXd AAT(3, 3);
				Eigen::MatrixXd Y1(3, 1);
				Eigen::MatrixXd Y2(3, 1);
				AAT.setZero();
				Y1.setZero();
				Y2.setZero();
				for (int pp = -Search_R; pp < Search_R + 1; pp++)
				{
					int iis = ii + pp * Interval;
					for (int qq = -Search_R; qq < Search_R + 1; qq++)
					{
						int jjs = jj + qq * Interval;
						if ((iis) >= 0 && (jjs) >= 0 &&
							(iis) < Result_Image->height && (jjs) < Result_Image->width)
						{

							if (Result_Image->at_result_valid(iis,jjs)!=false && Result_Image->at_result(iis, jjs).valid)
							{
								float iips = iis - ii;
								float jjps = jjs - jj;
								AAT(0, 0) += 1;
								AAT(0, 1) += iips;
								AAT(0, 2) += jjps;
								AAT(1, 1) += iips * iips;
								AAT(1, 2) += iips * jjps;
								AAT(2, 2) += jjps * jjps;
								Y1(0, 0) += Result_Image->at_result(iis, jjs).Displace_pixel.x;
								Y1(1, 0) += Result_Image->at_result(iis, jjs).Displace_pixel.x * iips;
								Y1(2, 0) += Result_Image->at_result(iis, jjs).Displace_pixel.x * jjps;
								Y2(0, 0) += Result_Image->at_result(iis, jjs).Displace_pixel.y;
								Y2(1, 0) += Result_Image->at_result(iis, jjs).Displace_pixel.y * iips;
								Y2(2, 0) += Result_Image->at_result(iis, jjs).Displace_pixel.y * jjps;
							}
						}
					}
				}

				if (AAT(0, 0) > 3 && AAT(0,0) >= ceil(MAX_STRIDE * (2 * (float)Search_R + 1.0) * (2 * (float)Search_R + 1.0)))
				{
					AAT(1, 0) = AAT(0, 1);
					AAT(2, 0) = AAT(0, 2);
					AAT(2, 1) = AAT(1, 2); 
					Eigen::MatrixXd X1 = AAT.ldlt().solve(Y1);
					Eigen::MatrixXd X2 = AAT.ldlt().solve(Y2);
					float P1_E = 0;
					float P2_E = 0;
					for (int pp = -Search_R; pp < Search_R + 1; pp++)
					{
						int iis = ii + pp * Interval;
						for (int qq = -Search_R; qq < Search_R + 1; qq++)
						{
							int jjs = jj + qq * Interval;
							if ((iis) >= 0 && (jjs) >= 0 &&
								(iis) < Result_Image->height && (jjs) < Result_Image->width)
							{
								if (Result_Image->at_result_valid(iis,jjs)!=false && Result_Image->at_result(iis, jjs).valid)
								{
									float iips = iis - ii;
									float jjps = jjs - jj;
									P1_E += abs(X1(0, 0) + X1(1, 0) * iips + X1(2, 0) * jjps - Result_Image->at_result(iis, jjs).Displace_pixel.x);
									P2_E += abs(X2(0, 0) + X2(1, 0) * iips + X2(2, 0) * jjps - Result_Image->at_result(iis, jjs).Displace_pixel.y);
								}
							}
						}
					}
					P1_E /= AAT(0, 0);
					P2_E /= AAT(0, 0);
					switch (sm)
					{
					case Cauchy:
						Result_Image->at_result(ii, jj).Exx = 1e6 * (X1(1));
						Result_Image->at_result(ii, jj).Eyy = 1e6 * (X2(2));
						Result_Image->at_result(ii, jj).Exy = 1e6 * (0.5 * (X1(2) + X2(1)));
						break;
					case Green_Lagrange:
						Result_Image->at_result(ii, jj).Exx = 1e6 * (X1(1) + 0.5 * X1(1) * X1(1) + 0.5 * X2(1) * X2(1));
						Result_Image->at_result(ii, jj).Eyy = 1e6 * (X2(2) + 0.5 * X1(2) * X1(2) + 0.5 * X2(2) * X2(2));
						Result_Image->at_result(ii, jj).Exy = 1e6 * (0.5 * (X1(2) + X2(1) + X1(1) * X1(2) + X2(1) * X2(2)));
						break;
					case Euler_Almansi:
						Result_Image->at_result(ii, jj).Exx = 1e6 * (X1(1) - 0.5 * X1(1) * X1(1) - 0.5 * X2(1) * X2(1));
						Result_Image->at_result(ii, jj).Eyy = 1e6 * (X2(2) - 0.5 * X1(2) * X1(2) - 0.5 * X2(2) * X2(2));
						Result_Image->at_result(ii, jj).Exy = 1e6 * (0.5 * (X1(2) + X2(1) - X1(1) * X1(2) - X2(1) * X2(2)));
						break;
					default:
						Result_Image->at_result(ii, jj).Exx = 1e6 * (X1(1));
						Result_Image->at_result(ii, jj).Eyy = 1e6 * (X2(2));
						Result_Image->at_result(ii, jj).Exy = 1e6 * (0.5 * (X1(2) + X2(1)));
						break;
					}
					float Eabs1 = 0.5 * (Result_Image->at_result(ii, jj).Exx + Result_Image->at_result(ii, jj).Eyy);
					float Eabs2 = sqrt(pow(0.5 * (Result_Image->at_result(ii, jj).Exx - Result_Image->at_result(ii, jj).Eyy), 2) + pow(Result_Image->at_result(ii, jj).Exy, 2));
					Result_Image->at_result(ii, jj).E1 = Eabs1 + Eabs2;
					Result_Image->at_result(ii, jj).E2 = Eabs1 - Eabs2;
					Result_Image->at_result(ii, jj).valid_e = true;
					Result_Image->at_result(ii, jj).error_e = P1_E > P2_E ? P1_E : P2_E;

				}
			}
		}
	}
	void DIC_algorithm::calculation_strain_pixel_3d(Image3D_Result* Result_Image, Strain_method sm, int Strain_r, int Interval, int Interval_N)
	{
		int Search_R = Strain_r;
		Search_R = Search_R < 1 ? 1 : Search_R;

#pragma omp parallel for
		for (int ii = 0; ii < Result_Image->height; ii = ii + Interval * Interval_N)
		{
			for (int jj = 0; jj < Result_Image->width; jj = jj + Interval * Interval_N)
			{
				if (Result_Image->need_stop)
				{
					continue;
				}
				if (!(Result_Image->at_result_valid(ii, jj) != false && Result_Image->at_result(ii, jj).valid && Result_Image->at_result(ii, jj).valid_d))
				{
					continue;
				}
				if (Result_Image->at_result_befero(ii, jj).valid_n && !Result_Image->at_result_befero(ii, jj).valid_number)
				{
					continue;
				}
				if (!Result_Image->at_result_befero(ii, jj).valid_n)
				{
					Eigen::Matrix3f AAT_surf;
					Eigen::Vector3f Y_surf;
					AAT_surf.setZero();
					Y_surf.setZero();
					int valid_number = 0;
					int mutiply_R = 1;
					for (int pp = -Search_R * mutiply_R; pp < Search_R * mutiply_R + 1; pp++)
					{
						int iis = ii + pp * Interval;
						for (int qq = -Search_R * mutiply_R; qq < Search_R * mutiply_R + 1; qq++)
						{
							int jjs = jj + qq * Interval;
							if (iis >= 0 && jjs >= 0 &&
								iis < Result_Image->height && jjs < Result_Image->width)
							{
								if (Result_Image->at_result_valid(iis, jjs) &&
									Result_Image->at_result(iis, jjs).valid && Result_Image->at_result(iis, jjs).valid_d)
								{
									float x = Result_Image->at_result_befero(iis, jjs).Cur_xyz.x;
									float y = Result_Image->at_result_befero(iis, jjs).Cur_xyz.y;
									float z = Result_Image->at_result_befero(iis, jjs).Cur_xyz.z;
									AAT_surf(0, 0) += 1.0;
									AAT_surf(0, 1) += x;
									AAT_surf(0, 2) += y;
									AAT_surf(1, 1) += x * x;
									AAT_surf(1, 2) += x * y;
									AAT_surf(2, 2) += y * y;
									Y_surf(0) += z;
									Y_surf(1) += x * z;
									Y_surf(2) += y * z;
									valid_number++;
								}
							}
						}
					}
					if (valid_number > 3 && valid_number >= ceil(MAX_STRIDE * (2 * (float)Search_R * mutiply_R + 1.0) * (2 * (float)Search_R * mutiply_R + 1.0)))
					{
						AAT_surf(1, 0) = AAT_surf(0, 1);
						AAT_surf(2, 0) = AAT_surf(0, 2);
						AAT_surf(2, 1) = AAT_surf(1, 2);
						Eigen::Vector3f coeff_plane = AAT_surf.ldlt().solve(Y_surf);
						float A = coeff_plane(1);
						float B = coeff_plane(2);
						float C = coeff_plane(0);
						Eigen::Vector3f Ze = Eigen::Vector3f(-A, -B, 1.0f).normalized();
						Eigen::Vector3f Xcand(1.0f, 0.0f, A);
						Eigen::Vector3f Xe = (Xcand - Ze * Ze.dot(Xcand)).normalized();
						if (Xe.dot(Eigen::Vector3f::UnitX()) < 0) Xe = -Xe;
						Eigen::Vector3f Ye = Ze.cross(Xe);
						Ye.normalize(); 
						Eigen::Matrix3f R_lw;
						R_lw.col(0) = Xe;
						R_lw.col(1) = Ye;
						R_lw.col(2) = Ze;
						Eigen::Matrix3f R = R_lw.transpose();
						Eigen::Vector3f Pw(
							Result_Image->at_result_befero(ii, jj).Cur_xyz.x,
							Result_Image->at_result_befero(ii, jj).Cur_xyz.y,
							Result_Image->at_result_befero(ii, jj).Cur_xyz.z
						);
						Eigen::Vector3f T = R * Pw;
						Result_Image->at_result_befero(ii, jj).R = R; 
						Result_Image->at_result_befero(ii, jj).T = T;
						Result_Image->at_result_befero(ii, jj).valid_number = true;
					}
					else
					{
						Result_Image->at_result_befero(ii, jj).valid_number = false;
					}
					Result_Image->at_result_befero(ii, jj).valid_n = true;
					if (!Result_Image->at_result_befero(ii, jj).valid_number)
					{
						continue;
					}
				}
			}
		}
#pragma omp parallel for
		for (int ii = 0; ii < Result_Image->height; ii = ii + Interval * Interval_N)
		{
			for (int jj = 0; jj < Result_Image->width; jj = jj + Interval * Interval_N)
			{
				if (Result_Image->need_stop)
				{
					continue;
				}
				if (!(Result_Image->at_result_valid(ii, jj) != false && Result_Image->at_result(ii, jj).valid && Result_Image->at_result(ii, jj).valid_d))
				{
					continue;
				}
				if (Result_Image->at_result_befero(ii, jj).valid_n && !Result_Image->at_result_befero(ii, jj).valid_number)
				{
					continue;
				}
				Eigen::Matrix3f AAT_surf;
				Eigen::Vector3f Y_surf;
				AAT_surf.setZero();
				Y_surf.setZero();
				int valid_number_surf = 0;
				int mutiply_R = 1;
				for (int pp = -Search_R * mutiply_R; pp < Search_R * mutiply_R + 1; pp++)
				{
					int iis = ii + pp * Interval;
					for (int qq = -Search_R * mutiply_R; qq < Search_R * mutiply_R + 1; qq++)
					{
						int jjs = jj + qq * Interval;
						if (iis >= 0 && jjs >= 0 &&
							iis < Result_Image->height && jjs < Result_Image->width)
						{
							if (Result_Image->at_result_valid(iis, jjs) &&
								Result_Image->at_result(iis, jjs).valid && Result_Image->at_result(iis, jjs).valid_d)
							{
								float x = Result_Image->at_result(iis, jjs).Cur_xyz.x;
								float y = Result_Image->at_result(iis, jjs).Cur_xyz.y;
								float z = Result_Image->at_result(iis, jjs).Cur_xyz.z;
								AAT_surf(0, 0) += 1.0;
								AAT_surf(0, 1) += x;
								AAT_surf(0, 2) += y;
								AAT_surf(1, 1) += x * x;
								AAT_surf(1, 2) += x * y;
								AAT_surf(2, 2) += y * y;
								Y_surf(0) += z;
								Y_surf(1) += x * z;
								Y_surf(2) += y * z;
								valid_number_surf++;
							}
						}
					}
				}

				Eigen::Matrix3f R_surf_now;
				Eigen::Vector3f T_surf_now;
				if (valid_number_surf > 3 && valid_number_surf >= ceil(MAX_STRIDE * (2 * (float)Search_R * mutiply_R + 1.0) * (2 * (float)Search_R * mutiply_R + 1.0)))
				{
					AAT_surf(1, 0) = AAT_surf(0, 1);
					AAT_surf(2, 0) = AAT_surf(0, 2);
					AAT_surf(2, 1) = AAT_surf(1, 2);
					Eigen::Vector3f coeff_plane = AAT_surf.ldlt().solve(Y_surf);
					float A = coeff_plane(1);
					float B = coeff_plane(2);
					float C = coeff_plane(0);
					Eigen::Vector3f Ze = Eigen::Vector3f(-A, -B, 1.0f).normalized();
					Eigen::Vector3f Xcand(1.0f, 0.0f, A);
					Eigen::Vector3f Xe = (Xcand - Ze * Ze.dot(Xcand)).normalized();
					if (Xe.dot(Eigen::Vector3f::UnitX()) < 0) Xe = -Xe;
					Eigen::Vector3f Ye = Ze.cross(Xe);
					Ye.normalize();
					Eigen::Matrix3f R_lw;
					R_lw.col(0) = Xe;
					R_lw.col(1) = Ye;
					R_lw.col(2) = Ze;
					R_surf_now = R_lw.transpose();
					Eigen::Vector3f Pw(
						Result_Image->at_result(ii, jj).Cur_xyz.x,
						Result_Image->at_result(ii, jj).Cur_xyz.y,
						Result_Image->at_result(ii, jj).Cur_xyz.z
					);
					T_surf_now = R_surf_now * Pw;
				}
				else
				{
					continue;
				}
				Eigen::MatrixXf AAT(3, 3);
				Eigen::MatrixXf Y1(3, 1);
				Eigen::MatrixXf Y2(3, 1);
				Eigen::MatrixXf Y3(3, 1);
				AAT.setZero();
				Y1.setZero();
				Y2.setZero();
				Y3.setZero();
				for (int pp = -Search_R; pp < Search_R + 1; pp++)
				{
					int iis = ii + pp * Interval;
					for (int qq = -Search_R; qq < Search_R + 1; qq++)
					{
						int jjs = jj + qq * Interval;
						if ((iis) >= 0 && (jjs) >= 0 &&
							(iis) < Result_Image->height && (jjs) < Result_Image->width)
						{
							if (Result_Image->at_result_valid(iis, jjs) != false && Result_Image->at_result(iis, jjs).valid
								&& Result_Image->at_result(iis, jjs).valid_d)
							{
								Eigen::Vector3f P_cc_ref(Result_Image->at_result_befero(iis, jjs).Cur_xyz.x,
									Result_Image->at_result_befero(iis, jjs).Cur_xyz.y,
									Result_Image->at_result_befero(iis, jjs).Cur_xyz.z);
								Eigen::Vector3f T_ref = Result_Image->at_result_befero(ii, jj).R * P_cc_ref - Result_Image->at_result_befero(ii, jj).T;
								Eigen::Vector3f P_cc_cur(Result_Image->at_result(iis, jjs).Cur_xyz.x,
									Result_Image->at_result(iis, jjs).Cur_xyz.y,
									Result_Image->at_result(iis, jjs).Cur_xyz.z);
								Eigen::Vector3f T_cur = R_surf_now * P_cc_cur - T_surf_now;
								float iips = T_ref.x();
								float jjps = T_ref.y();
								float new_dx = T_cur.x() - T_ref.x();
								float new_dy = T_cur.y() - T_ref.y();
								float new_dz = T_cur.z() - T_ref.z();
								AAT(0, 0) += 1.0;
								AAT(0, 1) += iips;
								AAT(0, 2) += jjps;
								AAT(1, 1) += iips * iips;
								AAT(1, 2) += iips * jjps;
								AAT(2, 2) += jjps * jjps;
								Y1(0, 0) += new_dx;
								Y1(1, 0) += new_dx * iips;
								Y1(2, 0) += new_dx * jjps;
								Y2(0, 0) += new_dy;
								Y2(1, 0) += new_dy * iips;
								Y2(2, 0) += new_dy * jjps;
								Y3(0, 0) += new_dz;
								Y3(1, 0) += new_dz * iips;
								Y3(2, 0) += new_dz * jjps;
							}
						}
					}
				}
				AAT(1, 0) = AAT(0, 1);
				AAT(2, 0) = AAT(0, 2);
				AAT(2, 1) = AAT(1, 2);
				auto AATldlt = AAT.ldlt();
				Eigen::MatrixXf X1 = AATldlt.solve(Y1);
				Eigen::MatrixXf X2 = AATldlt.solve(Y2);
				Eigen::MatrixXf X3 = AATldlt.solve(Y3);
				float P1_E = 0;
				float P2_E = 0;
				float P3_E = 0;
				for (int pp = -Search_R; pp < Search_R + 1; pp++)
				{
					int iis = ii + pp * Interval;
					for (int qq = -Search_R; qq < Search_R + 1; qq++)
					{
						int jjs = jj + qq * Interval;
						if ((iis) >= 0 && (jjs) >= 0 &&
							(iis) < Result_Image->height && (jjs) < Result_Image->width)
						{
							if (Result_Image->at_result_valid(iis, jjs) != false && Result_Image->at_result(iis, jjs).valid
								&& Result_Image->at_result(iis, jjs).valid_d)
							{
								Eigen::Vector3f P_cc_ref(Result_Image->at_result_befero(iis, jjs).Cur_xyz.x,
									Result_Image->at_result_befero(iis, jjs).Cur_xyz.y,
									Result_Image->at_result_befero(iis, jjs).Cur_xyz.z);
								Eigen::Vector3f T_ref = Result_Image->at_result_befero(ii, jj).R * P_cc_ref - Result_Image->at_result_befero(ii, jj).T;
								Eigen::Vector3f P_cc_cur(Result_Image->at_result(iis, jjs).Cur_xyz.x,
									Result_Image->at_result(iis, jjs).Cur_xyz.y,
									Result_Image->at_result(iis, jjs).Cur_xyz.z);
								Eigen::Vector3f T_cur = R_surf_now * P_cc_cur - T_surf_now;
								float iips = T_ref.x();
								float jjps = T_ref.y();
								float new_dx = T_cur.x() - T_ref.x();
								float new_dy = T_cur.y() - T_ref.y();
								float new_dz = T_cur.z() - T_ref.z();
								P1_E += abs(X1(0, 0) + X1(1, 0) * iips + X1(2, 0) * jjps - new_dx);
								P2_E += abs(X2(0, 0) + X2(1, 0) * iips + X2(2, 0) * jjps - new_dy);
								P3_E += abs(X3(0, 0) + X3(1, 0) * iips + X3(2, 0) * jjps - new_dz);
							}
						}
					}
				}
				P1_E /= AAT(0, 0);
				P2_E /= AAT(0, 0);
				P3_E /= AAT(0, 0);
				switch (sm)
				{
				case Cauchy:
					Result_Image->at_result(ii, jj).Exx = 1e6 * (X1(1));
					Result_Image->at_result(ii, jj).Eyy = 1e6 * (X2(2));
					Result_Image->at_result(ii, jj).Exy = 1e6 * (0.5 * (X1(2) + X2(1)));
					break;
				case Green_Lagrange:
					Result_Image->at_result(ii, jj).Exx = 1e6 * (X1(1) + 0.5 * X1(1) * X1(1) + 0.5 * X2(1) * X2(1) + 0.5 * X3(1) * X3(1));
					Result_Image->at_result(ii, jj).Eyy = 1e6 * (X2(2) + 0.5 * X1(2) * X1(2) + 0.5 * X2(2) * X2(2) + 0.5 * X3(2) * X3(2));
					Result_Image->at_result(ii, jj).Exy = 1e6 * (0.5 * (X1(2) + X2(1) + X1(1) * X1(2) + X2(1) * X2(2)));
					break;
				case Euler_Almansi:
					Result_Image->at_result(ii, jj).Exx = 1e6 * (X1(1) - 0.5 * X1(1) * X1(1) - 0.5 * X2(1) * X2(1) - 0.5 * X3(1) * X3(1));
					Result_Image->at_result(ii, jj).Eyy = 1e6 * (X2(2) - 0.5 * X1(2) * X1(2) - 0.5 * X2(2) * X2(2) - 0.5 * X3(2) * X3(2));
					Result_Image->at_result(ii, jj).Exy = 1e6 * (0.5 * (X1(2) + X2(1) - X1(1) * X1(2) - X2(1) * X2(2)));
					break;
				default:
					Result_Image->at_result(ii, jj).Exx = 1e6 * (X1(1));
					Result_Image->at_result(ii, jj).Eyy = 1e6 * (X2(2));
					Result_Image->at_result(ii, jj).Exy = 1e6 * (0.5 * (X1(2) + X2(1)));
					break;
				}
				float Eabs1 = 0.5 * (Result_Image->at_result(ii, jj).Exx + Result_Image->at_result(ii, jj).Eyy);
				float Eabs2 = sqrt(pow(0.5*(Result_Image->at_result(ii, jj).Exx - Result_Image->at_result(ii, jj).Eyy), 2) + pow(Result_Image->at_result(ii, jj).Exy, 2));
				Result_Image->at_result(ii, jj).E1 = Eabs1 + Eabs2;
				Result_Image->at_result(ii, jj).E2 = Eabs1 - Eabs2;
				Result_Image->at_result(ii, jj).valid_e = true;
				Result_Image->at_result(ii, jj).error_e = P1_E > P2_E ? P1_E : P2_E;
				Result_Image->at_result(ii, jj).error_e = Result_Image->at_result(ii, jj).error_e > P3_E ? Result_Image->at_result(ii, jj).error_e : P3_E;
			}
		}
	}

	void DIC_algorithm::calculation_guess_pixel(Image2D* Ref_Image, Image2D_Result* Result_Image
		, Eigen::MatrixXf Cross_matrix, int Num_weight, int window_R, int Interval)
	{
		Image2D_Result Re_temp = *Result_Image;
#pragma omp parallel for //collapse(2) schedule(dynamic)
		for (int ii = 0; ii < Result_Image->height; ii = ii + Interval)
		{
			for (int jj = 0; jj < Result_Image->width; jj = jj + Interval)
			{
				if (Result_Image->need_stop)
				{
					continue;
				}
				if (Ref_Image->mask_mat_ref.eg_mat(ii, jj) != 1)
				{
					continue;
				}
				if (Result_Image->at_result_valid(ii, jj) == false ||
					(Result_Image->at_result_valid(ii, jj) && !Result_Image->at_result(ii, jj).valid))
				{
					float du = 0;
					float dv = 0;
					float num = 0;
					float ncc = 0;
					for (int pp = (ii - window_R); pp < (ii + window_R + 1); pp++)
					{
						for (int qq = (jj - window_R); qq < (jj + window_R + 1); qq++)
						{
							if (pp < 0 || pp >= Result_Image->height || qq < 0 || qq >= Result_Image->width)
							{
								continue;
							}
							int index_x = pp - ii + window_R;
							int index_y = qq - jj + window_R;
							if (Cross_matrix(index_x, index_y))
							{
								if (Re_temp.at_result_valid(pp, qq) && Re_temp.at_result(pp, qq).valid)
								{
									if (Re_temp.at_result(pp, qq).NCC > ncc)
									{
										ncc = Re_temp.at_result(pp, qq).NCC;
										float delta_x = pp - ii;
										float delta_y = qq - jj;
										dv = (Re_temp.at_result(pp, qq).Displace_pixel.x - Re_temp.at_result(pp, qq).dvdp1 * delta_x - Re_temp.at_result(pp, qq).dvdp2 * delta_y);
										du = (Re_temp.at_result(pp, qq).Displace_pixel.y - Re_temp.at_result(pp, qq).dudp1 * delta_x - Re_temp.at_result(pp, qq).dudp2 * delta_y);
										num += 1;
									}
								}
							}
						}
					}
					if (num != 0)
					{
						Result_Image->at_result(ii, jj).Cur_pixel.x = ii + dv;
						Result_Image->at_result(ii, jj).Cur_pixel.y = jj + du;
						Result_Image->at_result(ii, jj).Displace_pixel.x = dv;
						Result_Image->at_result(ii, jj).Displace_pixel.y = du;
						Result_Image->at_result(ii, jj).NCC = ncc;
						Result_Image->at_result(ii, jj).iter = 1;
						Result_Image->at_result(ii, jj).valid = true;
					}
				}
			}
		}
	}

	std::vector<Point_2D_struct> DIC_algorithm::Gen_Undistort(
		std::vector<Point_2D_struct>& Pixel,
		std::vector<Camera_params>& cameras,
		int camera_number)
	{
		std::vector<Point_2D_struct> undistorted_pixels;
		undistorted_pixels.resize(static_cast<size_t>(camera_number)); // 预分配定长并按索引写入

		const int    max_iterations = 10;
		const double epsilon = 1e-6;

		for (int ps = 0; ps < camera_number; ++ps)
		{
			const Point_2D_struct& pt = Pixel[ps];
			const Camera_params& cam = cameras[ps];
			const Camera_params_I& I = cam.I;
			const Camera_params_DIS_K& K = cam.Dis_K;
			const Camera_params_DIS_P& P = cam.Dis_P;

			// 预计算倒数，减少除法
			const double inv_fx = 1.0 / I.fx;
			const double inv_fy = 1.0 / I.fy;

			// 归一化像素坐标（畸变后的）
			const double x_distorted = (pt.x - I.cx) * inv_fx;
			const double y_distorted = (pt.y - I.cy) * inv_fy;

			// 迭代求解去畸变
			double x_undistorted = x_distorted;
			double y_undistorted = y_distorted;
			double prev_x = x_undistorted; // 上一次迭代值（用于收敛判断）
			double prev_y = y_undistorted;

			for (int iter = 0; iter < max_iterations; ++iter)
			{
				const double r2 = x_undistorted * x_undistorted + y_undistorted * y_undistorted;
				const double r4 = r2 * r2;
				const double r6 = r4 * r2;

				const double radial_num = 1.0 + K.k1 * r2 + K.k2 * r4 + K.k3 * r6;
				const double radial_den = 1.0 + K.k4 * r2 + K.k5 * r4 + K.k6 * r6;
				const double radial = radial_den / radial_num; // 按你的公式保持不变

				// 切向畸变
				const double delta_x = 2.0 * P.p1 * x_undistorted * y_undistorted
					+ P.p2 * (r2 + 2.0 * x_undistorted * x_undistorted);
				const double delta_y = P.p1 * (r2 + 2.0 * y_undistorted * y_undistorted)
					+ 2.0 * P.p2 * x_undistorted * y_undistorted;

				x_undistorted = (x_distorted - delta_x) * radial;
				y_undistorted = (y_distorted - delta_y) * radial;

				// 正确更新“上一轮值”，避免变量遮蔽导致不收敛
				if (std::abs(x_undistorted - prev_x) < epsilon &&
					std::abs(y_undistorted - prev_y) < epsilon)
				{
					break;
				}
				prev_x = x_undistorted;
				prev_y = y_undistorted;
			}

			// 反归一化回像素坐标
			const double u_undistorted = x_undistorted * I.fx + I.cx;
			const double v_undistorted = y_undistorted * I.fy + I.cy;

			undistorted_pixels[static_cast<size_t>(ps)] =
				Point_2D_struct(static_cast<float>(u_undistorted),
					static_cast<float>(v_undistorted));
		}

		return undistorted_pixels;
	}


	Point_2D_struct DIC_algorithm::Gen_distort_pixel(Point_2D_struct pixels,
		Camera_params cameras)
	{

		const Camera_params_I& I = cameras.I;
		const Camera_params_DIS_K& K = cameras.Dis_K;
		const Camera_params_DIS_P& P = cameras.Dis_P;

		double x_undistorted = (pixels.x - I.cx) / I.fx;
		double y_undistorted = (pixels.y - I.cy) / I.fy;

		double r2 = x_undistorted * x_undistorted + y_undistorted * y_undistorted;
		double r4 = r2 * r2;
		double r6 = r4 * r2;
		double radial_num = 1.0 + K.k1 * r2 + K.k2 * r4 + K.k3 * r6;
		double radial_den = 1.0 + K.k4 * r2 + K.k5 * r4 + K.k6 * r6;
		double radial = radial_num / radial_den;
		double delta_x = 2.0 * P.p1 * x_undistorted * y_undistorted + P.p2 * (r2 + 2.0 * x_undistorted * x_undistorted);
		double delta_y = P.p1 * (r2 + 2.0 * y_undistorted * y_undistorted) + 2.0 * P.p2 * x_undistorted * y_undistorted;

		double x_distorted = x_undistorted * radial + delta_x;
		double y_distorted = y_undistorted * radial + delta_y;

		double u_distorted = x_distorted * I.fx + I.cx;
		double v_distorted = y_distorted * I.fy + I.cy;
		return Point_2D_struct(static_cast<float>(u_distorted),
			static_cast<float>(v_distorted));
	}
	Point_2D_struct DIC_algorithm::Gen_Undistort_pixel(Point_2D_struct pixels,
		Camera_params cameras)
	{
		const Camera_params_I& I = cameras.I;
		const Camera_params_DIS_K& K = cameras.Dis_K;
		const Camera_params_DIS_P& P = cameras.Dis_P;

		float x_distorted = (pixels.x - I.cx) / I.fx;
		float y_distorted = (pixels.y - I.cy) / I.fy;

		float x_undistorted = x_distorted;
		float y_undistorted = y_distorted;
		float x_undistorted_b = x_distorted;
		float y_undistorted_b = y_distorted;
		int max_iterations = 10;
		float max_f = I.fx > I.fy ? I.fx : I.fy;
		const float epsilon = 1e-3;
		for (int iter = 0; iter < max_iterations; ++iter)
		{
			float r2 = x_undistorted * x_undistorted + y_undistorted * y_undistorted;
			float r4 = r2 * r2;
			float r6 = r4 * r2;
			float radial_num = 1.0 + K.k1 * r2 + K.k2 * r4 + K.k3 * r6;
			float radial_den = 1.0 + K.k4 * r2 + K.k5 * r4 + K.k6 * r6;
			float radial =  radial_den / radial_num;

			// Tangential distortion
			float delta_x = 2.0 * P.p1 * x_undistorted * y_undistorted + P.p2 * (r2 + 2.0 * x_undistorted * x_undistorted);
			float delta_y = P.p1 * (r2 + 2.0 * y_undistorted * y_undistorted) + 2.0 * P.p2 * x_undistorted * y_undistorted;

			if (abs((x_undistorted / radial + delta_x) * I.fx + I.cx) +
				abs((y_undistorted / radial + delta_y) * I.fy + I.cy) < epsilon)
			{
				break;
			}
			x_undistorted = (x_distorted - delta_x) * radial;
			y_undistorted = (y_distorted - delta_y) * radial;

			x_undistorted_b = x_undistorted;
			y_undistorted_b = y_undistorted;
		}

		// Step 3: Denormalize the undistorted coordinates back to pixel space
		float u_undistorted = x_undistorted * I.fx + I.cx;
		float v_undistorted = y_undistorted * I.fy + I.cy;

		return Point_2D_struct(u_undistorted, v_undistorted);
	}
	
	Point_3D_struct DIC_algorithm::cal_xyz_from_uv_in_Ncam_SVD(
		const std::vector<Point_2D_struct>& pixel_Now,
		const std::vector<Eigen::MatrixXf>& Proj)
	{
		const int N = pixel_Now.size();

		Eigen::MatrixXd M(2 * N, 4);

		for (int i = 0; i < N; i++)
		{
			double u = pixel_Now[i].x;
			double v = pixel_Now[i].y;

			Eigen::MatrixXd P = Proj[i].cast<double>();

			M.row(2 * i + 0) = u * P.row(2) - P.row(0);
			M.row(2 * i + 1) = v * P.row(2) - P.row(1);
		}

		Eigen::JacobiSVD<Eigen::MatrixXd> svd(M, Eigen::ComputeFullV);
		const auto S = svd.singularValues();

		Eigen::Index idx_min;
		S.minCoeff(&idx_min);
		Eigen::Vector4d Xh = svd.matrixV().col(idx_min);

		double w = Xh(3);

		Point_3D_struct out;
		out.x = Xh(0) / w;
		out.y = Xh(1) / w;
		out.z = Xh(2) / w;

		return out;
	}
	Point_3D_struct DIC_algorithm::cal_xyz_from_uv_in_Ncam(const std::vector<Point_2D_struct>& pixel_Now, const std::vector<Eigen::MatrixXf>& Proj)
	{
		const int N = pixel_Now.size();
		Eigen::MatrixXf A = Eigen::MatrixXf::Zero(N * 2, 3);
		Eigen::MatrixXf B = Eigen::MatrixXf::Zero(N * 2, 1);
		for (int ii = 0; ii < N; ii++)
		{
			A(ii * 2, 0) = pixel_Now.at(ii).x * Proj.at(ii)(2, 0) - Proj.at(ii)(0, 0);
			A(ii * 2, 1) = pixel_Now.at(ii).x * Proj.at(ii)(2, 1) - Proj.at(ii)(0, 1);
			A(ii * 2, 2) = pixel_Now.at(ii).x * Proj.at(ii)(2, 2) - Proj.at(ii)(0, 2);
			A(ii * 2 + 1, 0) = pixel_Now.at(ii).y * Proj.at(ii)(2, 0) - Proj.at(ii)(1, 0);
			A(ii * 2 + 1, 1) = pixel_Now.at(ii).y * Proj.at(ii)(2, 1) - Proj.at(ii)(1, 1);
			A(ii * 2 + 1, 2) = pixel_Now.at(ii).y * Proj.at(ii)(2, 2) - Proj.at(ii)(1, 2);
			B(ii * 2, 0) = Proj.at(ii)(0, 3) - pixel_Now.at(ii).x * Proj.at(ii)(2, 3);
			B(ii * 2 + 1, 0) = Proj.at(ii)(1, 3) - pixel_Now.at(ii).y * Proj.at(ii)(2, 3);
		}
		Eigen::Vector3f XYZ = A.bdcSvd(Eigen::ComputeThinU | Eigen::ComputeThinV).solve(B);
		Point_3D_struct Pointxyz;
		Pointxyz.x = XYZ(0);
		Pointxyz.y = XYZ(1);
		Pointxyz.z = XYZ(2);
		return Pointxyz;
	}

}