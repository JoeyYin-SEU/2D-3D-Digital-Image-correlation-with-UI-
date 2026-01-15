#include "DIC_algorithm_double.h"
namespace DIC_DOUBLE
{
	void DIC_algorithm_double::calculation_2D_global(Image2D_double* Ref_Image, Image2D_double* Cur_Image, std::vector<Sind_struct_double>& Sind
		, Image2D_Result_double* Result_Image, DIC_Params params, long long* milliseconds, long long* cos_Time, bool has_calibra, Camera_params param)
	{
		Result_Image->valid_points = 0;
		
		
		if (!(Ref_Image->GetDICparam() == params) 
			|| (params.order == First_order && (Ref_Image->hess_mat.get_hess_ptr() == nullptr))
			|| (params.order == Second_order && (Ref_Image->hess_mat.get_hess2_ptr() == nullptr))
			|| (params.order == D32_mixed && (Ref_Image->hess_mat.get_hess2_ptr() == nullptr)|| (Ref_Image->hess_mat.get_hess_ptr() == nullptr)))
		{
			Ref_Image->SetDICparam(params);
			Ref_Image->perform_interpcoef();
			Ref_Image->perform_hess();
		}
		
		if (!(Cur_Image->GetDICparam() == params) || (Cur_Image->mean_mat.eg_mat == nullptr))
		{
			Cur_Image->SetDICparam(params);
			Cur_Image->perform_interpcoef();
			Cur_Image->perform_mean_value();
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
					if (Ref_Image->hess_mat.at_hess(Sind_copy[ii].pos.x,Sind_copy[ii].pos.y).valid)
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
					if (Ref_Image->hess_mat.at_hess2(Sind_copy[ii].pos.x,Sind_copy[ii].pos.y).valid)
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
					if (Ref_Image->hess_mat.at_hess(Sind_copy[ii].pos.x,Sind_copy[ii].pos.y).valid)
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
					if (Ref_Image->hess_mat.at_hess(Sind_copy[ii].pos.x,Sind_copy[ii].pos.y).valid)
					{
						Sind.push_back(Sind_copy[ii]);
					}
				}
			}
			break;
		}

		double Num_weight = 0;
		int window_R = params.radius;
		int duak_R = window_R * window_R;
		Eigen::MatrixXd Cross_matrix = Eigen::MatrixXd::Zero(window_R * 2 + 1, window_R * 2 + 1);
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
		for (int ii = 0; ii < Sind.size(); ii++)
		{
			bool use_befor = false;
			if (Sind[ii].valid == false)
			{
				calculation_initial_pixel(Ref_Image, Cur_Image, Result_Image, round(Sind[ii].pos.x)
					, round(Sind[ii].pos.y), round(Sind[ii].pos.x), round(Sind[ii].pos.y), params.radius
					, params.search_R, params.search_Step, params.Min_corr);
				use_befor = false;
			}
			else
			{
				calculation_initial_pixel_with_guess(Ref_Image, Cur_Image, Result_Image, round(Sind[ii].pos.x)
					, round(Sind[ii].pos.y), Sind[ii].dic_p, Cross_matrix, Num_weight,params.radius
					, params.search_R, params.search_Step, params.Min_corr);
				use_befor = true;
			}
			switch (params.order)
			{
			case First_order:
				calculation_icgn_pixel(Ref_Image, Cur_Image, Result_Image, round(Sind[ii].pos.x)
					, round(Sind[ii].pos.y), Cross_matrix, Num_weight, window_R
					, params.search_R, params.Min_corr, params.Min_error, use_befor, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
				break;
			case Second_order:
				calculation_icgn_pixel2(Ref_Image, Cur_Image, Result_Image, round(Sind[ii].pos.x)
					, round(Sind[ii].pos.y), Cross_matrix, Num_weight, window_R
					, params.search_R, params.Min_corr, params.Min_error, use_befor, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
				break;
			case D32_mixed:
				calculation_icgn_pixel(Ref_Image, Cur_Image, Result_Image, round(Sind[ii].pos.x)
					, round(Sind[ii].pos.y), Cross_matrix, Num_weight, window_R
					, params.search_R, params.Min_corr, params.Min_error, use_befor, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
				break;
			default:
				calculation_icgn_pixel(Ref_Image, Cur_Image, Result_Image, round(Sind[ii].pos.x)
					, round(Sind[ii].pos.y), Cross_matrix, Num_weight, window_R
					, params.search_R, params.Min_corr, params.Min_error, use_befor, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
				break;
			}
			if (Result_Image->eg_mat[(int)round(Sind[ii].pos.x)][(int)round(Sind[ii].pos.y)].valid)
			{
				Sind[ii].pos_view.x = Result_Image->eg_mat[(int)round(Sind[ii].pos.x)][(int)round(Sind[ii].pos.y)].Cur_pixel.x;
				Sind[ii].pos_view.y = Result_Image->eg_mat[(int)round(Sind[ii].pos.x)][(int)round(Sind[ii].pos.y)].Cur_pixel.y;
				Sind[ii].dic_p = Result_Image->eg_mat[(int)round(Sind[ii].pos.x)][(int)round(Sind[ii].pos.y)];
				Sind[ii].valid = true;
			}
			else
			{
				Sind[ii].valid = false;
			}
		}
		std::vector<Pixel_2D_struct_double> pos_link;
		for (int ii = 0; ii < Sind.size(); ii++)
		{
			pos_link.push_back(Sind[ii].pos);
		}

		*milliseconds = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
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
		*cos_Time = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - *milliseconds;
		*milliseconds = 0;
		if (!Result_Image->need_stop)
		{
			if (has_calibra)
			{

			}
			else
			{
#pragma omp parallel for //collapse(2)
				for (int ii = 0; ii < Ref_Image->eg_mat.rows(); ii++)
				{
					for (int jj = 0; jj < Ref_Image->eg_mat.cols(); jj++)
					{
						if (Result_Image->eg_mat[ii][jj].valid)
						{
							Result_Image->before_mat[ii][jj].Displace_pixel.x = Result_Image->eg_mat[ii][jj].Displace_pixel.x;
							Result_Image->before_mat[ii][jj].Displace_pixel.y = Result_Image->eg_mat[ii][jj].Displace_pixel.y;
							Result_Image->before_mat[ii][jj].dudp1 = Result_Image->eg_mat[ii][jj].dudp1;
							Result_Image->before_mat[ii][jj].dudp2 = Result_Image->eg_mat[ii][jj].dudp2;
							Result_Image->before_mat[ii][jj].dvdp1 = Result_Image->eg_mat[ii][jj].dvdp1;
							Result_Image->before_mat[ii][jj].dvdp2 = Result_Image->eg_mat[ii][jj].dvdp2;
							Result_Image->before_mat[ii][jj].valid = true;
						}
					}
				}
			}
			if (!params.D3_flag && params.cal_e)
			{
				calculation_strain_pixel(Result_Image, params.cal_e_r, params.interval);
			}
		}
	}
	void DIC_algorithm_double::calculation_3D_global(Image2D_double* Ref_Image, Image2D_double* Cur_Image, std::vector<Image2D_double> &Cur_Image_view,
		std::vector<Camera_params> param, int view_number, std::vector<Sind_struct_double>& Sind,
		Image3D_Result_double* Result_Image, Image2D_Result_double* result_2d_flag, DIC_Params params, bool first_frame, long long* milliseconds, long long* cos_Time)
	{
		std::vector<Eigen::MatrixXd> Proj(view_number);

		for (int ps = 0; ps < view_number; ps++)
		{
			Proj[ps] = param[ps].Get_P_matrix().cast<double>();
		}
		if (first_frame)
		{
			for (int ps = 1; ps < view_number; ps++)
			{
				result_2d_flag->set(Ref_Image->eg_mat.rows(), Ref_Image->eg_mat.cols());
				calculation_3D_global_view(Ref_Image, &Cur_Image_view[ps - 1], param[0], param[ps], Sind,
					result_2d_flag, params, milliseconds, cos_Time);
				for (int ii = 0; ii < Ref_Image->eg_mat.rows(); ii++)
				{
					for (int jj = 0; jj < Ref_Image->eg_mat.cols(); jj++)
					{
						if (result_2d_flag->eg_mat[ii][jj].valid)
						{
							Result_Image->eg_mat[ii][jj].View[ps] = result_2d_flag->eg_mat[ii][jj];
						}
					}
				}
			}
#pragma omp parallel for //collapse(2)
			for (int ii = 0; ii < Ref_Image->eg_mat.rows(); ii++)
			{
				for (int jj = 0; jj < Ref_Image->eg_mat.cols(); jj++)
				{
					bool all_pass = true;
					std::vector<Point_2D_struct_double> pixel_now(view_number);

					for (int ps = 1; ps < view_number; ps++)
					{
						if (Result_Image->eg_mat[ii][jj].View[ps].valid)
						{
							pixel_now[ps].x = Result_Image->eg_mat[ii][jj].View[ps].Cur_pixel.y;
							pixel_now[ps].y = Result_Image->eg_mat[ii][jj].View[ps].Cur_pixel.x;
						}
						else
						{
							all_pass = false;
							break;
						}
					}
					if (all_pass)
					{
						pixel_now[0].x = jj;
						pixel_now[0].y = ii;
						auto undispixel=Gen_Undistort_pixel(pixel_now, param, view_number);
						auto p3 = cal_xyz_from_uv_in_Ncam(undispixel, Proj);
						Result_Image->eg_mat[ii][jj].Cur_xyz = p3;
						Result_Image->eg_mat[ii][jj].valid = true;
						Result_Image->eg_mat[ii][jj].NCC_2d = 1;
						Result_Image->eg_mat[ii][jj].Iter_2d = 0;
						double ncc_3d = 1;
						int iter_3d = 0;
						for (int ps = 1; ps < view_number; ps++)
						{
							ncc_3d = ncc_3d < Result_Image->eg_mat[ii][jj].View[ps].NCC ? ncc_3d : Result_Image->eg_mat[ii][jj].View[ps].NCC;
							iter_3d = iter_3d > Result_Image->eg_mat[ii][jj].View[ps].iter ? iter_3d : Result_Image->eg_mat[ii][jj].View[ps].iter;
						}
						Result_Image->eg_mat[ii][jj].NCC_3d = ncc_3d;
						Result_Image->eg_mat[ii][jj].Iter_3d = iter_3d;
					}
				}
			}
		}
		else
		{
			result_2d_flag->set(Ref_Image->eg_mat.rows(), Ref_Image->eg_mat.cols());
			for (int ii = 0; ii < Ref_Image->eg_mat.rows(); ii++)
			{
				for (int jj = 0; jj < Ref_Image->eg_mat.cols(); jj++)
				{
					if (Result_Image->before_mat[ii][jj].bef[0].valid)
					{
						result_2d_flag->before_mat[ii][jj] = Result_Image->before_mat[ii][jj].bef[0];
					}
				}
			}
			calculation_2D_global_view(Ref_Image, Cur_Image, Sind
				, result_2d_flag, params,milliseconds, cos_Time);
			for (int ii = 0; ii < Ref_Image->eg_mat.rows(); ii++)
			{
				for (int jj = 0; jj < Ref_Image->eg_mat.cols(); jj++)
				{
					if (result_2d_flag->eg_mat[ii][jj].valid)
					{
						Result_Image->eg_mat[ii][jj].View[0] = result_2d_flag->eg_mat[ii][jj];
					}
				}
			}
			for (int ps = 1; ps < view_number; ps++)
			{
				result_2d_flag->set(Ref_Image->eg_mat.rows(), Ref_Image->eg_mat.cols());
				for (int ii = 0; ii < Ref_Image->eg_mat.rows(); ii++)
				{
					for (int jj = 0; jj < Ref_Image->eg_mat.cols(); jj++)
					{
						if (Result_Image->before_mat[ii][jj].bef[ps].valid)
						{
							result_2d_flag->before_mat[ii][jj] = Result_Image->before_mat[ii][jj].bef[ps];
						}
					}
				}
				calculation_3D_global_view(Ref_Image, &Cur_Image_view[ps - 1], param[0], param[ps], Sind,
					result_2d_flag, params, milliseconds, cos_Time);
				for (int ii = 0; ii < Ref_Image->eg_mat.rows(); ii++)
				{
					for (int jj = 0; jj < Ref_Image->eg_mat.cols(); jj++)
					{
						Result_Image->eg_mat[ii][jj].View[ps] = result_2d_flag->eg_mat[ii][jj];
					}
				}
			}

			if (!Result_Image->need_stop)
			{
#pragma omp parallel for //collapse(2)
				for (int ii = 0; ii < Ref_Image->eg_mat.rows(); ii++)
				{
					for (int jj = 0; jj < Ref_Image->eg_mat.cols(); jj++)
					{
						bool all_pass = true;
						std::vector<Point_2D_struct_double> pixel_now(view_number);

						for (int ps = 1; ps < view_number; ps++)
						{
							if (Result_Image->eg_mat[ii][jj].View[ps].valid)
							{
								pixel_now[ps].x = Result_Image->eg_mat[ii][jj].View[ps].Cur_pixel.y;
								pixel_now[ps].y = Result_Image->eg_mat[ii][jj].View[ps].Cur_pixel.x;
							}
							else
							{
								all_pass = false;
								break;
							}
						}
						if (all_pass)
						{
							pixel_now[0].x = jj;
							pixel_now[0].y = ii;
							auto undispixel = Gen_Undistort_pixel(pixel_now, param, view_number);
							auto p3 = cal_xyz_from_uv_in_Ncam(undispixel, Proj);
							Result_Image->eg_mat[ii][jj].Cur_xyz = p3;
							Result_Image->eg_mat[ii][jj].valid = true;
							Result_Image->eg_mat[ii][jj].NCC_2d = Result_Image->eg_mat[ii][jj].View[0].NCC;
							Result_Image->eg_mat[ii][jj].Iter_2d = Result_Image->eg_mat[ii][jj].View[0].iter;
							double ncc_3d = 1;
							int iter_3d = 0;
							for (int ps = 1; ps < view_number; ps++)
							{
								ncc_3d = ncc_3d < Result_Image->eg_mat[ii][jj].View[ps].NCC ? ncc_3d : Result_Image->eg_mat[ii][jj].View[ps].NCC;
								iter_3d = iter_3d > Result_Image->eg_mat[ii][jj].View[ps].iter ? iter_3d : Result_Image->eg_mat[ii][jj].View[ps].iter;
							}
							Result_Image->eg_mat[ii][jj].NCC_3d = ncc_3d;
							Result_Image->eg_mat[ii][jj].Iter_3d = iter_3d;
							if (Result_Image->before_mat[ii][jj].valid)
							{
								Result_Image->eg_mat[ii][jj].Displace_xyz.x = Result_Image->eg_mat[ii][jj].Cur_xyz.x - Result_Image->before_mat[ii][jj].Cur_xyz.x;
								Result_Image->eg_mat[ii][jj].Displace_xyz.y = Result_Image->eg_mat[ii][jj].Cur_xyz.y - Result_Image->before_mat[ii][jj].Cur_xyz.y;
								Result_Image->eg_mat[ii][jj].Displace_xyz.z = Result_Image->eg_mat[ii][jj].Cur_xyz.z - Result_Image->before_mat[ii][jj].Cur_xyz.z;
							}
							if (!params.D3_flag && params.cal_e)
							{
								calculation_strain_pixel_3d(Result_Image, params.cal_e_r, params.interval);
							}
						}
					}
				}
			}
		}
	}

	void DIC_algorithm_double::calculation_2D_global_view(Image2D_double* Ref_Image, Image2D_double* Cur_Image, std::vector<Sind_struct_double>& Sind
		, Image2D_Result_double* Result_Image, DIC_Params params, long long* milliseconds, long long* cos_Time)
	{
		Result_Image->valid_points = 0;

		if (!(Ref_Image->GetDICparam() == params)
			|| (params.order == First_order && (Ref_Image->hess_mat.get_hess_ptr() == nullptr))
			|| (params.order == Second_order && (Ref_Image->hess_mat.get_hess2_ptr() == nullptr))
			|| (params.order == D32_mixed && (Ref_Image->hess_mat.get_hess2_ptr() == nullptr) || (Ref_Image->hess_mat.get_hess_ptr() == nullptr)))
		{
			Ref_Image->SetDICparam(params);
			Ref_Image->perform_interpcoef();
			Ref_Image->perform_hess();
		}

		if (!(Cur_Image->GetDICparam() == params) || (Cur_Image->mean_mat.eg_mat == nullptr))
		{
			Cur_Image->SetDICparam(params);
			Cur_Image->perform_interpcoef();
			Cur_Image->perform_mean_value();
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
					if (Ref_Image->hess_mat.at_hess(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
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
					if (Ref_Image->hess_mat.at_hess2(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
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
					if (Ref_Image->hess_mat.at_hess(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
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
					if (Ref_Image->hess_mat.at_hess(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
					{
						Sind.push_back(Sind_copy[ii]);
					}
				}
			}
			break;
		}

		double Num_weight = 0;
		int window_R = params.radius;
		int duak_R = window_R * window_R;
		Eigen::MatrixXd Cross_matrix = Eigen::MatrixXd::Zero(window_R * 2 + 1, window_R * 2 + 1);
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
		for (int ii = 0; ii < Sind.size(); ii++)
		{
			bool use_befor = false;
			if (Sind[ii].valid == false)
			{
				calculation_initial_pixel(Ref_Image, Cur_Image, Result_Image, round(Sind[ii].pos.x)
					, round(Sind[ii].pos.y), round(Sind[ii].pos.x), round(Sind[ii].pos.y), params.radius
					, params.search_R, params.search_Step, params.Min_corr);
				use_befor = false;
			}
			else
			{
				calculation_initial_pixel_with_guess(Ref_Image, Cur_Image, Result_Image, round(Sind[ii].pos.x)
					, round(Sind[ii].pos.y), Sind[ii].dic_p, Cross_matrix, Num_weight, params.radius
					, params.search_R, params.search_Step, params.Min_corr);
				use_befor = true;
			}
			switch (params.order)
			{
			case First_order:
				calculation_icgn_pixel(Ref_Image, Cur_Image, Result_Image, round(Sind[ii].pos.x)
					, round(Sind[ii].pos.y), Cross_matrix, Num_weight, window_R
					, params.search_R, params.Min_corr, params.Min_error, use_befor, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
				break;
			case Second_order:
				calculation_icgn_pixel2(Ref_Image, Cur_Image, Result_Image, round(Sind[ii].pos.x)
					, round(Sind[ii].pos.y), Cross_matrix, Num_weight, window_R
					, params.search_R, params.Min_corr, params.Min_error, use_befor, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
				break;
			case D32_mixed:
				calculation_icgn_pixel(Ref_Image, Cur_Image, Result_Image, round(Sind[ii].pos.x)
					, round(Sind[ii].pos.y), Cross_matrix, Num_weight, window_R
					, params.search_R, params.Min_corr, params.Min_error, use_befor, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
				break;
			default:
				calculation_icgn_pixel(Ref_Image, Cur_Image, Result_Image, round(Sind[ii].pos.x)
					, round(Sind[ii].pos.y), Cross_matrix, Num_weight, window_R
					, params.search_R, params.Min_corr, params.Min_error, use_befor, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
				break;
			}
			if (Result_Image->eg_mat[(int)round(Sind[ii].pos.x)][(int)round(Sind[ii].pos.y)].valid)
			{
				Sind[ii].pos_view.x = Result_Image->eg_mat[(int)round(Sind[ii].pos.x)][(int)round(Sind[ii].pos.y)].Cur_pixel.x;
				Sind[ii].pos_view.y = Result_Image->eg_mat[(int)round(Sind[ii].pos.x)][(int)round(Sind[ii].pos.y)].Cur_pixel.y;
				Sind[ii].dic_p = Result_Image->eg_mat[(int)round(Sind[ii].pos.x)][(int)round(Sind[ii].pos.y)];
				Sind[ii].valid = true;
			}
			else
			{
				Sind[ii].valid = false;
			}
		}
		std::vector<Pixel_2D_struct_double> pos_link;
		for (int ii = 0; ii < Sind.size(); ii++)
		{
			pos_link.push_back(Sind[ii].pos);
		}

		*milliseconds = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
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
		*cos_Time = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - *milliseconds;
		*milliseconds = 0;
	}
	void DIC_algorithm_double::calculation_3D_global_view(Image2D_double* Ref_Image, Image2D_double* Cur_Image, Camera_params param_L, Camera_params param_R, std::vector<Sind_struct_double>& Sind,
		Image2D_Result_double* Result_Image, DIC_Params params, long long* milliseconds, long long* cos_Time)
	{
		Result_Image->valid_points = 0;

		if (!(Ref_Image->GetDICparam() == params)
			|| (params.order == First_order && (Ref_Image->hess_mat.get_hess_ptr() == nullptr))
			|| (params.order == Second_order && (Ref_Image->hess_mat.get_hess2_ptr() == nullptr))
			|| (params.order == D32_mixed && (Ref_Image->hess_mat.get_hess2_ptr() == nullptr) || (Ref_Image->hess_mat.get_hess_ptr() == nullptr)))
		{
			Ref_Image->SetDICparam(params);
			Ref_Image->perform_interpcoef();
			Ref_Image->perform_hess();
		}

		if (!(Cur_Image->GetDICparam() == params) || (Cur_Image->mean_mat.eg_mat == nullptr))
		{
			Cur_Image->SetDICparam(params);
			Cur_Image->perform_interpcoef();
			Cur_Image->perform_mean_value();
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
					if (Ref_Image->hess_mat.at_hess(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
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
					if (Ref_Image->hess_mat.at_hess2(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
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
					if (Ref_Image->hess_mat.at_hess2(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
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
					if (Ref_Image->hess_mat.at_hess(Sind_copy[ii].pos.x, Sind_copy[ii].pos.y).valid)
					{
						Sind.push_back(Sind_copy[ii]);
					}
				}
			}
			break;
		}

		double Num_weight = 0;
		int window_R = params.radius;
		int duak_R = window_R * window_R;
		Eigen::MatrixXd Cross_matrix = Eigen::MatrixXd::Zero(window_R * 2 + 1, window_R * 2 + 1);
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
		
		Eigen::MatrixXd Proj_m = param_R.Get_P_matrix_from(param_L).cast<double>();
		for (int ii = 0; ii < Sind.size(); ii++)
		{
			bool use_befor = false;
			if (Sind[ii].valid == false)
			{
				calculation_initial_pixel_view(Ref_Image, Cur_Image, Proj_m, Result_Image, round(Sind[ii].pos.x)
					, round(Sind[ii].pos.y), round(Sind[ii].pos.x), round(Sind[ii].pos.y), params.radius
					, params.search_Step, params.Min_corr);
				use_befor = false;
			}
			else
			{
				calculation_initial_pixel_with_guess_view(Ref_Image, Cur_Image, Proj_m, Result_Image, round(Sind[ii].pos.x)
					, round(Sind[ii].pos.y), (Sind[ii].pos_view.x)
					, (Sind[ii].pos_view.y), Sind[ii].dic_p, Cross_matrix, Num_weight, params.radius
					, params.search_Step, params.Min_corr);
				use_befor = true;
			}
			switch (params.order)
			{
			case First_order:
				calculation_icgn_pixel(Ref_Image, Cur_Image, Result_Image, round(Sind[ii].pos.x)
					, round(Sind[ii].pos.y), Cross_matrix, Num_weight, window_R
					, params.search_R, params.Min_corr, params.Min_error, use_befor, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
				break;
			case Second_order:
				calculation_icgn_pixel2(Ref_Image, Cur_Image, Result_Image, round(Sind[ii].pos.x)
					, round(Sind[ii].pos.y), Cross_matrix, Num_weight, window_R
					, params.search_R, params.Min_corr, params.Min_error, use_befor, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
				break;
			case D32_mixed:
				calculation_icgn_pixel2(Ref_Image, Cur_Image, Result_Image, round(Sind[ii].pos.x)
					, round(Sind[ii].pos.y), Cross_matrix, Num_weight, window_R
					, params.search_R, params.Min_corr, params.Min_error, use_befor, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
				break;
			default:
				calculation_icgn_pixel(Ref_Image, Cur_Image, Result_Image, round(Sind[ii].pos.x)
					, round(Sind[ii].pos.y), Cross_matrix, Num_weight, window_R
					, params.search_R, params.Min_corr, params.Min_error, use_befor, params.stop_g, params.max_iter, params.area_type, params.interpolation_base);
				break;
			}
			if (Result_Image->eg_mat[(int)round(Sind[ii].pos.x)][(int)round(Sind[ii].pos.y)].valid)
			{
				Sind[ii].dic_p = Result_Image->eg_mat[(int)round(Sind[ii].pos.x)][(int)round(Sind[ii].pos.y)];
				Sind[ii].valid = true;
			}
			else
			{
				Sind[ii].valid = false;
			}
		}
		std::vector<Pixel_2D_struct_double> pos_link;
		for (int ii = 0; ii < Sind.size(); ii++)
		{
			pos_link.push_back(Sind[ii].pos);
		}

		*milliseconds = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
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
		*cos_Time = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - *milliseconds;
		*milliseconds = 0;
		if (!Result_Image->need_stop)
		{
#pragma omp parallel for //collapse(2)
			for (int ii = 0; ii < Ref_Image->eg_mat.rows(); ii++)
			{
				for (int jj = 0; jj < Ref_Image->eg_mat.cols(); jj++)
				{
					if (Result_Image->eg_mat[ii][jj].valid)
					{
						Result_Image->before_mat[ii][jj].Displace_pixel.x = Result_Image->eg_mat[ii][jj].Displace_pixel.x;
						Result_Image->before_mat[ii][jj].Displace_pixel.y = Result_Image->eg_mat[ii][jj].Displace_pixel.y;
						Result_Image->before_mat[ii][jj].dudp1 = Result_Image->eg_mat[ii][jj].dudp1;
						Result_Image->before_mat[ii][jj].dudp2 = Result_Image->eg_mat[ii][jj].dudp2;
						Result_Image->before_mat[ii][jj].dvdp1 = Result_Image->eg_mat[ii][jj].dvdp1;
						Result_Image->before_mat[ii][jj].dvdp2 = Result_Image->eg_mat[ii][jj].dvdp2;
						Result_Image->before_mat[ii][jj].valid = true;
					}
				}
			}
		}
	}
	DIC_Min_Max_params DIC_algorithm_double::auto_detect_speckle_area(Image2D_double* Image,Image2D_Mask_double* mask, DIC_auto_ROI_type method, DIC_auto_ROI_params params, bool gpu_enable)
	{
		double min_value = std::numeric_limits<double>::max();
		double max_value = -std::numeric_limits<double>::max();
		for (int ii = 0; ii < Image->eg_mat.rows(); ++ii)
		{
			for (int jj = 0; jj < Image->eg_mat.cols(); ++jj)
			{
				mask->eg_mat(ii, jj) = 0;
			}
		}
		switch (method)
		{
		case Grad_std:
		{
			for (int ii = params.window_R; ii < Image->eg_mat.rows() - params.window_R; ++ii)
			{
				for (int jj = params.window_R; jj < Image->eg_mat.cols() - params.window_R; ++jj)
				{
					Eigen::MatrixXd Dis_matrix = Eigen::MatrixXd::Zero(params.window_R * 2 - 1, params.window_R * 2 - 1);
					for (int pp = ii - params.window_R + 1; pp < ii + params.window_R; pp++)
					{
						for (int qq = ii - params.window_R + 1; qq < ii + params.window_R; qq++)
						{
							Dis_matrix(pp - ii + params.window_R - 1, qq - jj + params.window_R - 1) =
								abs(Image->eg_mat(pp + 1, qq + 1) - Image->eg_mat(pp - 1, qq + 1)
									+ Image->eg_mat(pp + 1, qq) - Image->eg_mat(pp - 1, qq)
									+ Image->eg_mat(pp + 1, qq - 1) - Image->eg_mat(pp - 1, qq - 1))
								+ abs(Image->eg_mat(pp + 1, qq + 1) - Image->eg_mat(pp + 1, qq - 1)
									+ Image->eg_mat(pp, qq + 1) - Image->eg_mat(pp, qq - 1)
									+ Image->eg_mat(pp - 1, qq + 1) - Image->eg_mat(pp - 1, qq - 1));
						}
					}
					double mean_value;
					for (int pp = 0; pp < params.window_R * 2 - 1; pp++)
					{
						for (int qq = 0; qq < params.window_R * 2 - 1; qq++)
						{
							mean_value += Dis_matrix(pp, qq);
						}
					}
					mean_value /= pow((double)(params.window_R * 2 - 1), 2);
					if (mean_value > params.threshold)
					{
						mask->eg_mat(ii, jj) = 1;
					}
					max_value = max_value > mean_value ? max_value : mean_value;
					min_value = min_value < mean_value ? min_value : mean_value;
				}
			}
			DIC_Min_Max_params par;
			par.min_value = min_value;
			par.max_value = max_value;
			return par;
		}
			break;
		case ZNCC:
		{
			for (int ii = params.window_R; ii < Image->eg_mat.rows() - params.window_R; ++ii)
			{
				for (int jj = params.window_R; jj < Image->eg_mat.cols() - params.window_R; ++jj)
				{
					double min_delta = std::numeric_limits<double>::max();
					if (ii - params.window_R - params.Step > 0 && jj - params.window_R - params.Step > 0
						&& ii + params.window_R - params.Step < Image->eg_mat.rows() && jj + params.window_R - params.Step < Image->eg_mat.cols())
					{
						double mean_ref = 0;
						double mean_cur = 0;
						double sum_mm = 0;
						double sum_r = 0;
						double sum_c = 0;
						for (int pp = ii - params.window_R; pp <= ii + params.window_R; pp++)
						{
							for (int qq = jj - params.window_R; qq <= jj + params.window_R; qq++)
							{
								mean_ref += Image->eg_mat(pp, qq);
								mean_cur += Image->eg_mat(pp - params.Step, qq - params.Step);
							}
						}
						mean_ref /= pow((double)(params.window_R * 2 + 1), 2);
						mean_cur /= pow((double)(params.window_R * 2 + 1), 2);
						for (int pp = ii - params.window_R; pp <= ii + params.window_R; pp++)
						{
							for (int qq = jj - params.window_R; qq <= jj + params.window_R; qq++)
							{
								double sub_ref = Image->eg_mat(pp, qq) - mean_ref;
								double sub_cur = Image->eg_mat(pp - params.Step, qq - params.Step) - mean_cur;
								sum_mm += sub_ref * sub_cur;
								sum_r += sub_ref * sub_ref;
								sum_c += sub_cur * sub_cur;
							}
						}
						if (sum_r != 0 && sum_c != 0 && sqrt(sum_r / pow((double)(params.window_R * 2 + 1), 2)) > params.threshold_2)
						{
							double corr_now = sum_mm / sqrt(sum_r * sum_c);
							min_delta = min_delta < abs(1 - corr_now) ? min_delta : abs(1 - corr_now);
						}
					}
					if (ii - params.window_R + params.Step > 0 && jj - params.window_R - params.Step > 0
						&& ii + params.window_R + params.Step < Image->eg_mat.rows() && jj + params.window_R - params.Step < Image->eg_mat.cols())
					{
						double mean_ref = 0;
						double mean_cur = 0;
						double sum_mm = 0;
						double sum_r = 0;
						double sum_c = 0;
						for (int pp = ii - params.window_R; pp <= ii + params.window_R; pp++)
						{
							for (int qq = jj - params.window_R; qq <= jj + params.window_R; qq++)
							{
								mean_ref += Image->eg_mat(pp, qq);
								mean_cur += Image->eg_mat(pp + params.Step, qq - params.Step);
							}
						}
						mean_ref /= pow((double)(params.window_R * 2 + 1), 2);
						mean_cur /= pow((double)(params.window_R * 2 + 1), 2);
						for (int pp = ii - params.window_R; pp <= ii + params.window_R; pp++)
						{
							for (int qq = jj - params.window_R; qq <= jj + params.window_R; qq++)
							{
								double sub_ref = Image->eg_mat(pp, qq) - mean_ref;
								double sub_cur = Image->eg_mat(pp + params.Step, qq - params.Step) - mean_cur;
								sum_mm += sub_ref * sub_cur;
								sum_r += sub_ref * sub_ref;
								sum_c += sub_cur * sub_cur;
							}
						}
						if (sum_r != 0 && sum_c != 0 && sqrt(sum_r / pow((double)(params.window_R * 2 + 1), 2)) > params.threshold_2)
						{
							double corr_now = sum_mm / sqrt(sum_r * sum_c);
							min_delta = min_delta < abs(1 - corr_now) ? min_delta : abs(1 - corr_now);
						}
					}
					if (ii - params.window_R - params.Step > 0 && jj - params.window_R + params.Step > 0
						&& ii + params.window_R - params.Step < Image->eg_mat.rows() && jj + params.window_R + params.Step < Image->eg_mat.cols())
					{
						double mean_ref = 0;
						double mean_cur = 0;
						double sum_mm = 0;
						double sum_r = 0;
						double sum_c = 0;
						for (int pp = ii - params.window_R; pp <= ii + params.window_R; pp++)
						{
							for (int qq = jj - params.window_R; qq <= jj + params.window_R; qq++)
							{
								mean_ref += Image->eg_mat(pp, qq);
								mean_cur += Image->eg_mat(pp - params.Step, qq + params.Step);
							}
						}
						mean_ref /= pow((double)(params.window_R * 2 + 1), 2);
						mean_cur /= pow((double)(params.window_R * 2 + 1), 2);
						for (int pp = ii - params.window_R; pp <= ii + params.window_R; pp++)
						{
							for (int qq = jj - params.window_R; qq <= jj + params.window_R; qq++)
							{
								double sub_ref = Image->eg_mat(pp, qq) - mean_ref;
								double sub_cur = Image->eg_mat(pp - params.Step, qq + params.Step) - mean_cur;
								sum_mm += sub_ref * sub_cur;
								sum_r += sub_ref * sub_ref;
								sum_c += sub_cur * sub_cur;
							}
						}
						if (sum_r != 0 && sum_c != 0 && sqrt(sum_r / pow((double)(params.window_R * 2 + 1), 2)) > params.threshold_2)
						{
							double corr_now = sum_mm / sqrt(sum_r * sum_c);
							min_delta = min_delta < abs(1 - corr_now) ? min_delta : abs(1 - corr_now);
						}
					}

					if (ii - params.window_R + params.Step > 0 && jj - params.window_R + params.Step > 0
						&& ii + params.window_R + params.Step < Image->eg_mat.rows() && jj + params.window_R + params.Step < Image->eg_mat.cols())
					{
						double mean_ref = 0;
						double mean_cur = 0;
						double sum_mm = 0;
						double sum_r = 0;
						double sum_c = 0;
						for (int pp = ii - params.window_R; pp <= ii + params.window_R; pp++)
						{
							for (int qq = jj - params.window_R; qq <= jj + params.window_R; qq++)
							{
								mean_ref += Image->eg_mat(pp, qq);
								mean_cur += Image->eg_mat(pp + params.Step, qq + params.Step);
							}
						}
						mean_ref /= pow((double)(params.window_R * 2 + 1), 2);
						mean_cur /= pow((double)(params.window_R * 2 + 1), 2);
						for (int pp = ii - params.window_R; pp <= ii + params.window_R; pp++)
						{
							for (int qq = jj - params.window_R; qq <= jj + params.window_R; qq++)
							{
								double sub_ref = Image->eg_mat(pp, qq) - mean_ref;
								double sub_cur = Image->eg_mat(pp + params.Step, qq + params.Step) - mean_cur;
								sum_mm += sub_ref * sub_cur;
								sum_r += sub_ref * sub_ref;
								sum_c += sub_cur * sub_cur;
							}
						}
						if (sum_r != 0 && sum_c != 0 && sqrt(sum_r / pow((double)(params.window_R * 2 + 1), 2)) > params.threshold_2)
						{
							double corr_now = sum_mm / sqrt(sum_r * sum_c);
							min_delta = min_delta < abs(1 - corr_now) ? min_delta : abs(1 - corr_now);
						}
					}
					if (min_delta != std::numeric_limits<double>::max())
					{
						if (min_delta > params.threshold)
						{
							mask->eg_mat(ii, jj) = 1;
						}
						max_value = max_value > min_delta ? max_value : min_delta;
						min_value = min_value < min_delta ? min_value : min_delta;
					}
				}
			}
			DIC_Min_Max_params par;
			par.min_value = min_value;
			par.max_value = max_value;
			return par;
		}
			break;
		}
	}
	void DIC_algorithm_double::calculation_initial_pixel(Image2D_double* Ref_Image, Image2D_double* Cur_Image, Image2D_Result_double* Result_Image
		, int point_x, int point_y, int point_x_ini, int point_y_ini
		, int window_R, int search_R, int search_step, double Min_corr)
	{
		int ii = point_x;
		int jj = point_y;
		int ii_new = point_x_ini;
		int jj_new = point_y_ini;
		Result_Image->eg_mat[ii][jj].valid = false;
		Result_Image->eg_mat[ii][jj].valid_first = false;

		if ((Ref_Image->hess_mat.get_hess_ptr() != nullptr && Ref_Image->hess_mat.at_hess(ii, jj).valid)
			|| (Ref_Image->hess_mat.get_hess2_ptr() != nullptr && Ref_Image->hess_mat.at_hess2(ii, jj).valid))
		{
			Eigen::MatrixXd Dis_matrix = Eigen::MatrixXd::Zero(window_R * 2 + 1, window_R * 2 + 1);

			// 计算Dis_matrix
			if ((Ref_Image->hess_mat.get_hess_ptr() != nullptr && Ref_Image->hess_mat.at_hess(ii, jj).valid))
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
			else if ((Ref_Image->hess_mat.get_hess2_ptr() != nullptr && Ref_Image->hess_mat.at_hess2(ii, jj).valid))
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

			double corr_max = 0;
			int pixel_x = 0;
			int pixel_y = 0;

			// 并行化外部循环
#pragma omp parallel for collapse(2) shared(corr_max, pixel_x, pixel_y) 
			for (int pp = left_pixel; pp <= right_pixel; pp += search_step)
			{
				for (int qq = up_pixel; qq <= down_pixel; qq += search_step)
				{
					double sum_mm = 0, sum_c = 0, sum_r = 0;

					// 内部循环不能并行化，因为它们依赖于外部循环的结果
					for (int tt = pp - window_R; tt <= pp + window_R; tt++)
					{
						for (int ss = qq - window_R; ss <= qq + window_R; ss++)
						{
							double sub_ref = Dis_matrix(ss - qq + window_R, tt - pp + window_R);
							double sub_cur = Cur_Image->eg_mat(ss, tt) - Cur_Image->mean_mat.eg_mat[qq][pp].mean_val;
							sum_mm += sub_ref * sub_cur;
							sum_r += sub_ref * sub_ref;
							sum_c += sub_cur * sub_cur;
						}
					}
					double corr_now = sum_mm / sqrt(sum_r * sum_c);

					// 使用临界区来保证对共享变量的安全访问
#pragma omp critical
					{
						if (corr_now > corr_max)
						{
							corr_max = corr_now;
							pixel_x = qq;
							pixel_y = pp;
						}
					}
				}
			}

			if (corr_max > Min_corr)
			{
				Result_Image->eg_mat[ii][jj].Cur_pixel.x = pixel_x;
				Result_Image->eg_mat[ii][jj].Cur_pixel.y = pixel_y;
				Result_Image->eg_mat[ii][jj].Displace_pixel.x = pixel_x - ii;
				Result_Image->eg_mat[ii][jj].Displace_pixel.y = pixel_y - jj;
				Result_Image->eg_mat[ii][jj].valid = false;
				Result_Image->eg_mat[ii][jj].valid_first = true;
			}
		}
	}

	void DIC_algorithm_double::calculation_initial_pixel_with_guess(Image2D_double* Ref_Image, Image2D_double* Cur_Image, Image2D_Result_double* Result_Image
		, int point_x, int point_y, DIC_Result_2D_struct_double guess_r, Eigen::MatrixXd Cross_matrix, int Num_weight
		, int window_R, int search_R, int search_step, double Min_corr)
	{
		int ii = point_x;
		int jj = point_y;
		int ii_new = guess_r.Cur_pixel.x;
		int jj_new = guess_r.Cur_pixel.y;
		Result_Image->eg_mat[ii][jj].valid = false;
		Result_Image->eg_mat[ii][jj].valid_first = false;

		if ((Ref_Image->hess_mat.get_hess_ptr() != nullptr && Ref_Image->hess_mat.at_hess(ii,jj).valid) 
			|| (Ref_Image->hess_mat.get_hess2_ptr() != nullptr && Ref_Image->hess_mat.at_hess2(ii, jj).valid))
		{
			Eigen::MatrixXd Dis_matrix = Eigen::MatrixXd::Zero(window_R * 2 + 1, window_R * 2 + 1);

			// 计算Dis_matrix
			if ((Ref_Image->hess_mat.get_hess_ptr() != nullptr && Ref_Image->hess_mat.at_hess(ii, jj).valid))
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
			else if ((Ref_Image->hess_mat.get_hess2_ptr() != nullptr && Ref_Image->hess_mat.at_hess2(ii, jj).valid))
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

			double corr_max = 0;
			int pixel_x = 0;
			int pixel_y = 0;

			// 并行化外部循环
#pragma omp parallel for collapse(2) shared(corr_max, pixel_x, pixel_y)
			for (int pps = left_pixel; pps <= right_pixel; pps += search_step)
			{
				for (int qqs = up_pixel; qqs <= down_pixel; qqs += search_step)
				{
					double sum_mm = 0, sum_c = 0, sum_r = 0;
					bool success = true;

					// 内部循环无法并行化，因为依赖外部循环的结果
					for (int pp = - window_R; pp <= + window_R; pp++)
					{
						for (int qq = - window_R; qq <= + window_R; qq++)
						{
							double delta_x = pp;
							double delta_y = qq;

							// 计算变换后的坐标
							double tran_x = qqs + delta_x + guess_r.dudp1 * delta_x + guess_r.dudp2 * delta_y;
							double tran_y = pps + delta_y + guess_r.dvdp1 * delta_x + guess_r.dvdp2 * delta_y;
							int tran_x_floor = round(tran_x);
							int tran_y_floor = round(tran_y);

							// 检查变换后的坐标是否有效
							if (tran_x_floor < 0 || tran_y_floor < 1 ||
								tran_x_floor >= Cur_Image->eg_mat.rows() || tran_y_floor >= Cur_Image->eg_mat.cols())
							{
								success = false;
								break;
							}

							double sub_ref = Dis_matrix(pp + window_R, qq + window_R);
							double sub_cur = Cur_Image->eg_mat(tran_x_floor, tran_y_floor) - Cur_Image->mean_mat.eg_mat[qqs][pps].mean_val;

							// 累加计算
							sum_mm += sub_ref * sub_cur;
							sum_r += sub_ref * sub_ref;
							sum_c += sub_cur * sub_cur;
						}
						if (!success) break;  // 如果无效，退出循环
					}

					if (success)
					{
						double corr_now = sum_mm / sqrt(sum_r * sum_c);

						// 更新最大相关性值，使用临界区保护共享变量
#pragma omp critical
						{
							if (corr_now > corr_max)
							{
								corr_max = corr_now;
								pixel_x = qqs;
								pixel_y = pps;
							}
						}
					}
				}
			}

			// 如果找到的最大相关性大于阈值，更新结果
			if (corr_max > Min_corr)
			{
				Result_Image->eg_mat[ii][jj].Cur_pixel.x = pixel_x;
				Result_Image->eg_mat[ii][jj].Cur_pixel.y = pixel_y;
				Result_Image->eg_mat[ii][jj].Displace_pixel.x = pixel_x - ii;
				Result_Image->eg_mat[ii][jj].Displace_pixel.y = pixel_y - jj;
				Result_Image->eg_mat[ii][jj].valid = false;
				Result_Image->eg_mat[ii][jj].valid_first = true;
			}
		}
	}

	void DIC_algorithm_double::calculation_initial_pixel_view(Image2D_double* Ref_Image, Image2D_double* Cur_Image, Eigen::MatrixXd Proj, Image2D_Result_double* Result_Image
		, int point_x, int point_y, int point_x_ini, int point_y_ini
		, int window_R, int search_step, double Min_corr)
	{
		int ii = point_x;
		int jj = point_y;
		int ii_new = point_x_ini;
		int jj_new = point_y_ini;
		Result_Image->eg_mat[ii][jj].valid = false;
		Result_Image->eg_mat[ii][jj].valid_first = false;
		
		if ((Ref_Image->hess_mat.get_hess_ptr() != nullptr && Ref_Image->hess_mat.at_hess(ii,jj).valid) 
			|| (Ref_Image->hess_mat.get_hess2_ptr() != nullptr && Ref_Image->hess_mat.at_hess2(ii, jj).valid))
		{
			Eigen::MatrixXd Dis_matrix = Eigen::MatrixXd::Zero(window_R * 2 + 1, window_R * 2 + 1);

			// 计算Dis_matrix
			if ((Ref_Image->hess_mat.get_hess_ptr() != nullptr && Ref_Image->hess_mat.at_hess(ii, jj).valid))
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
			else if ((Ref_Image->hess_mat.get_hess2_ptr() != nullptr && Ref_Image->hess_mat.at_hess2(ii, jj).valid))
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

			double corr_max = 0;
			int pixel_x = 0;
			int pixel_y = 0;

			double a = Proj(0, 0) * (double)point_y + Proj(0, 1) * (double)point_x + Proj(0, 2);
			double b = Proj(1, 0) * (double)point_y + Proj(1, 1) * (double)point_x + Proj(1, 2);
			double c = Proj(2, 0) * (double)point_y + Proj(2, 1) * (double)point_x + Proj(2, 2);
			double nu = a * a + b * b;
			nu = nu ? 1. / sqrt(nu) : 1.;
			a *= nu; b *= nu; c *= nu;

			if (fabs(a / b) < fabs(b / a))
			{
#pragma omp parallel shared(corr_max, pixel_x, pixel_y) 
				for (unsigned int qq = window_R; qq < (Cur_Image->eg_mat.cols() - window_R); qq = qq + search_step)
				{
					int pp = (-c - a * qq) / b;       
					if (pp < window_R || pp >= (Cur_Image->eg_mat.rows() - window_R))
					{
						continue;
					}
					double sum_mm = 0, sum_c = 0, sum_r = 0;

					// 内部循环不能并行化，因为它们依赖于外部循环的结果
					for (int tt = pp - window_R; tt <= pp + window_R; tt++)
					{
						for (int ss = qq - window_R; ss <= qq + window_R; ss++)
						{
							double sub_ref = Dis_matrix(tt - pp + window_R, ss - qq + window_R);
							double sub_cur = Cur_Image->eg_mat(tt, ss) - Cur_Image->mean_mat.eg_mat[pp][qq].mean_val;
							sum_mm += sub_ref * sub_cur;
							sum_r += sub_ref * sub_ref;
							sum_c += sub_cur * sub_cur;
						}
					}
					double corr_now = sum_mm / sqrt(sum_r * sum_c);

					// 使用临界区来保证对共享变量的安全访问
#pragma omp critical
					{
						if (corr_now > corr_max)
						{
							corr_max = corr_now;
							pixel_x = pp;
							pixel_y = qq;
						}
					}
				}
			}
			else
			{
#pragma omp parallel shared(corr_max, pixel_x, pixel_y) 
				for (unsigned int pp = window_R; pp < (Cur_Image->eg_mat.rows() - window_R); pp = pp + search_step)
				{
					int qq = -(b * pp + c) / a;
					if (qq < window_R || qq >= (Cur_Image->eg_mat.cols() - 1))
					{
						continue;
					}				
					double sum_mm = 0, sum_c = 0, sum_r = 0;

					// 内部循环不能并行化，因为它们依赖于外部循环的结果
					for (int tt = pp - window_R; tt <= pp + window_R; tt++)
					{
						for (int ss = qq - window_R; ss <= qq + window_R; ss++)
						{
							double sub_ref = Dis_matrix(tt - pp + window_R, ss - qq + window_R);
							double sub_cur = Cur_Image->eg_mat(tt, ss) - Cur_Image->mean_mat.eg_mat[pp][qq].mean_val;
							sum_mm += sub_ref * sub_cur;
							sum_r += sub_ref * sub_ref;
							sum_c += sub_cur * sub_cur;
						}
					}
					double corr_now = sum_mm / sqrt(sum_r * sum_c);

					// 使用临界区来保证对共享变量的安全访问
#pragma omp critical
					{
						if (corr_now > corr_max)
						{
							corr_max = corr_now;
							pixel_x = pp;
							pixel_y = qq;
						}
					}
				}            

			}
			if (corr_max > Min_corr)
			{
				Result_Image->eg_mat[ii][jj].Cur_pixel.x = pixel_x;
				Result_Image->eg_mat[ii][jj].Cur_pixel.y = pixel_y;
				Result_Image->eg_mat[ii][jj].Displace_pixel.x = pixel_x - ii;
				Result_Image->eg_mat[ii][jj].Displace_pixel.y = pixel_y - jj;
				Result_Image->eg_mat[ii][jj].valid = false;
				Result_Image->eg_mat[ii][jj].valid_first = true;
			}
		}
	}

	void DIC_algorithm_double::calculation_initial_pixel_with_guess_view(Image2D_double* Ref_Image, Image2D_double* Cur_Image, Eigen::MatrixXd Proj, Image2D_Result_double* Result_Image
		, int point_x, int point_y, double point_x_view, double point_y_view, DIC_Result_2D_struct_double guess_r, Eigen::MatrixXd Cross_matrix, int Num_weight
		, int window_R, int search_step, double Min_corr)
	{
		int ii = point_x;
		int jj = point_y;
		Result_Image->eg_mat[ii][jj].valid = false;
		Result_Image->eg_mat[ii][jj].valid_first = false;

		if ((Ref_Image->hess_mat.get_hess_ptr() != nullptr && Ref_Image->hess_mat.at_hess(ii, jj).valid)
			|| (Ref_Image->hess_mat.get_hess2_ptr() != nullptr && Ref_Image->hess_mat.at_hess2(ii, jj).valid))
		{
			Eigen::MatrixXd Dis_matrix = Eigen::MatrixXd::Zero(window_R * 2 + 1, window_R * 2 + 1);

			// 计算Dis_matrix
			if ((Ref_Image->hess_mat.get_hess_ptr() != nullptr && Ref_Image->hess_mat.at_hess(ii, jj).valid))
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
			else if ((Ref_Image->hess_mat.get_hess2_ptr() != nullptr && Ref_Image->hess_mat.at_hess2(ii, jj).valid))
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
			double corr_max = 0;
			int pixel_x = 0;
			int pixel_y = 0;

			double a = Proj(0, 0) * (double)point_y_view + Proj(0, 1) * (double)point_x_view + Proj(0, 2);
			double b = Proj(1, 0) * (double)point_y_view + Proj(1, 1) * (double)point_x_view + Proj(1, 2);
			double c = Proj(2, 0) * (double)point_y_view + Proj(2, 1) * (double)point_x_view + Proj(2, 2);
			double nu = a * a + b * b;
			nu = nu ? 1. / sqrt(nu) : 1.;
			a *= nu; b *= nu; c *= nu;

			if (fabs(a / b) < fabs(b / a))
			{
#pragma omp parallel shared(corr_max, pixel_x, pixel_y) 
				for (unsigned int qq = window_R; qq < (Cur_Image->eg_mat.cols() - window_R); qq = qq + search_step)
				{
					int pp = (-c - a * qq) / b;
					if (pp < window_R || pp >= (Cur_Image->eg_mat.rows() - window_R));
					{
						continue;
					}

					double sum_mm = 0, sum_c = 0, sum_r = 0;
					bool success = true;

					// 内部循环无法并行化，因为依赖外部循环的结果
					for (int tt = -window_R; tt <= +window_R; tt++)
					{
						for (int ss = -window_R; ss <= +window_R; ss++)
						{
							double delta_x = tt;
							double delta_y = ss;

							// 计算变换后的坐标
							double tran_x = qq + delta_x + guess_r.dudp1 * delta_x + guess_r.dudp2 * delta_y;
							double tran_y = pp + delta_y + guess_r.dvdp1 * delta_x + guess_r.dvdp2 * delta_y;
							int tran_x_floor = round(tran_x);
							int tran_y_floor = round(tran_y);

							// 检查变换后的坐标是否有效
							if (tran_x_floor < 0 || tran_y_floor < 1 ||
								tran_x_floor >= Cur_Image->eg_mat.rows() || tran_y_floor >= Cur_Image->eg_mat.cols())
							{
								success = false;
								break;
							}

							double sub_ref = Dis_matrix(tt + window_R, ss + window_R);
							double sub_cur = Cur_Image->eg_mat(tran_x_floor, tran_y_floor) - Cur_Image->mean_mat.eg_mat[pp][qq].mean_val;

							// 累加计算
							sum_mm += sub_ref * sub_cur;
							sum_r += sub_ref * sub_ref;
							sum_c += sub_cur * sub_cur;
						}
						if (!success) break;  // 如果无效，退出循环
					}

					if (success)
					{
						double corr_now = sum_mm / sqrt(sum_r * sum_c);

						// 更新最大相关性值，使用临界区保护共享变量
#pragma omp critical
						{
							if (corr_now > corr_max)
							{
								corr_max = corr_now;
								pixel_x = pp;
								pixel_y = qq;
							}
						}
					}
				}
			}
			else
			{
#pragma omp parallel shared(corr_max, pixel_x, pixel_y) 
				for (unsigned int pp = window_R; pp < (Cur_Image->eg_mat.rows() - window_R); pp = pp + search_step)
				{
					int qq = -(b * pp + c) / a;
					if (qq < window_R || qq >= (Cur_Image->eg_mat.cols() - 1))
					{
						continue;
					}					

					double sum_mm = 0, sum_c = 0, sum_r = 0;
					bool success = true;

					// 内部循环无法并行化，因为依赖外部循环的结果
					for (int tt = -window_R; tt <= +window_R; tt++)
					{
						for (int ss = -window_R; ss <= +window_R; ss++)
						{
							double delta_x = tt;
							double delta_y = ss;

							// 计算变换后的坐标
							double tran_x = pp + delta_x + guess_r.dudp1 * delta_x + guess_r.dudp2 * delta_y;
							double tran_y = qq + delta_y + guess_r.dvdp1 * delta_x + guess_r.dvdp2 * delta_y;
							int tran_x_floor = round(tran_x);
							int tran_y_floor = round(tran_y);

							// 检查变换后的坐标是否有效
							if (tran_x_floor < 0 || tran_y_floor < 1 ||
								tran_x_floor >= Cur_Image->eg_mat.rows() || tran_y_floor >= Cur_Image->eg_mat.cols())
							{
								success = false;
								break;
							}

							double sub_ref = Dis_matrix(tt + window_R, ss + window_R);
							double sub_cur = Cur_Image->eg_mat(tran_x_floor, tran_y_floor) - Cur_Image->mean_mat.eg_mat[pp][qq].mean_val;

							// 累加计算
							sum_mm += sub_ref * sub_cur;
							sum_r += sub_ref * sub_ref;
							sum_c += sub_cur * sub_cur;
						}
						if (!success) break;  // 如果无效，退出循环
					}

					if (success)
					{
						double corr_now = sum_mm / sqrt(sum_r * sum_c);

						// 更新最大相关性值，使用临界区保护共享变量
#pragma omp critical
						{
							if (corr_now > corr_max)
							{
								corr_max = corr_now;
								pixel_x = pp;
								pixel_y = qq;
							}
						}
					}
				}

			}
			if (corr_max > Min_corr)
			{
				Result_Image->eg_mat[ii][jj].Cur_pixel.x = pixel_x;
				Result_Image->eg_mat[ii][jj].Cur_pixel.y = pixel_y;
				Result_Image->eg_mat[ii][jj].Displace_pixel.x = pixel_x - ii;
				Result_Image->eg_mat[ii][jj].Displace_pixel.y = pixel_y - jj;
				Result_Image->eg_mat[ii][jj].valid = false;
				Result_Image->eg_mat[ii][jj].valid_first = true;
			}


			// 如果找到的最大相关性大于阈值，更新结果
			if (corr_max > Min_corr)
			{
				Result_Image->eg_mat[ii][jj].Cur_pixel.x = pixel_x;
				Result_Image->eg_mat[ii][jj].Cur_pixel.y = pixel_y;
				Result_Image->eg_mat[ii][jj].Displace_pixel.x = pixel_x - ii;
				Result_Image->eg_mat[ii][jj].Displace_pixel.y = pixel_y - jj;
				Result_Image->eg_mat[ii][jj].valid = false;
				Result_Image->eg_mat[ii][jj].valid_first = true;
			}
		}
	}
	//void DIC_algorithm_double::calculation_icgn_sind(
	//	Image2D_double* Ref_Image, Image2D_double* Cur_Image, Image2D_Result_double* Result_Image,
	//	std::vector<Pixel_2D_struct_double> Sind, Eigen::MatrixXd Cross_matrix, int Num_weight,
	//	int window_R, int Step, int search_R, double Min_corr, double Min_error, double stop_g,
	//	int max_iter, Window_Cross_type cross, Interpolation_method interp)
	//{
	//	// 初始化参数
	//	int rows = Ref_Image->eg_mat.rows();
	//	int cols = Ref_Image->eg_mat.cols();
	//	std::vector<std::vector<bool>> visited(rows, std::vector<bool>(cols, false));
	//	moodycamel::ConcurrentQueue<Task> taskQueue;  // 使用 moodycamel 的 ConcurrentQueue
	//	std::atomic<int> activeThreads(0); // 当前活动线程数
	//	std::atomic<bool> done(false); // 标识任务是否完成
	//	std::atomic<int> remainingTasks(Sind.size()); // 任务剩余计数
	//	// 将初始种子点加入任务队列
	//	for (const auto& seed : Sind) {
	//		taskQueue.enqueue({ seed, seed });  // 初始任务的父像素为自身
	//		visited[seed.x][seed.y] = true;
	//	}
	//	// 线程数等于硬件并发支持的线程数
	//	int numThreads = std::thread::hardware_concurrency();
	//	if (numThreads == 0) numThreads = 4;  // 默认使用4个线程
	//	std::vector<std::thread> workers;
	//	// 工作线程函数
	//	auto workerFunc = [&]() {
	//		while (true) {
	//			Task task;
	//			// 尝试从队列中取出任务
	//			if (taskQueue.try_dequeue(task)) {
	//				activeThreads++;
	//				Pixel_2D_struct_double current = task.current;
	//				Pixel_2D_struct_double parent = task.parent;
	//				double delta_x_neighbor = static_cast<double>(current.x - parent.x);
	//				double delta_y_neighbor = static_cast<double>(current.y - parent.y);
	//				Result_Image->eg_mat[current.x][current.y].Displace_pixel.x =
	//					Result_Image->eg_mat[parent.x][parent.y].Displace_pixel.x
	//					+ Result_Image->eg_mat[parent.x][parent.y].dvdp1 * delta_x_neighbor
	//					+ Result_Image->eg_mat[parent.x][parent.y].dvdp2 * delta_y_neighbor;
	//				Result_Image->eg_mat[current.x][current.y].Displace_pixel.y =
	//					Result_Image->eg_mat[parent.x][parent.y].Displace_pixel.y
	//					+ Result_Image->eg_mat[parent.x][parent.y].dudp1 * delta_x_neighbor
	//					+ Result_Image->eg_mat[parent.x][parent.y].dudp2 * delta_y_neighbor;
	//				Result_Image->eg_mat[current.x][current.y].dudp1 = Result_Image->eg_mat[parent.x][parent.y].dudp1;
	//				Result_Image->eg_mat[current.x][current.y].dudp2 = Result_Image->eg_mat[parent.x][parent.y].dudp2;
	//				Result_Image->eg_mat[current.x][current.y].dvdp1 = Result_Image->eg_mat[parent.x][parent.y].dvdp1;
	//				Result_Image->eg_mat[current.x][current.y].dvdp2 = Result_Image->eg_mat[parent.x][parent.y].dvdp2;
	//				Result_Image->eg_mat[current.x][current.y].valid = false;
	//				Result_Image->eg_mat[current.x][current.y].valid_first = true;
	//				calculation_icgn_pixel(Ref_Image, Cur_Image, Result_Image, current.x, current.y,
	//					Cross_matrix, Num_weight, window_R, search_R, Min_corr, Min_error, false, stop_g, max_iter, cross, interp);
	//				if (!Result_Image->eg_mat[current.x][current.y].valid && Result_Image->before_mat[current.x][current.y].valid) {
	//					calculation_icgn_pixel(Ref_Image, Cur_Image, Result_Image, current.x, current.y,
	//						Cross_matrix, Num_weight, window_R, search_R, Min_corr, Min_error, true, stop_g, max_iter, cross, interp);
	//				}
	//				if (Result_Image->eg_mat[current.x][current.y].valid) {
	//					std::vector<Pixel_2D_struct_double> neighbors = {
	//						Pixel_2D_struct_double{current.x - Step, current.y},
	//						Pixel_2D_struct_double{current.x + Step, current.y},
	//						Pixel_2D_struct_double{current.x, current.y - Step},
	//						Pixel_2D_struct_double{current.x, current.y + Step}
	//					};
	//					for (const auto& neighbor : neighbors) {
	//						if (neighbor.x >= 0 && neighbor.x < rows && neighbor.y >= 0 && neighbor.y < cols &&
	//							Ref_Image->mask_mat.eg_mat(neighbor.x, neighbor.y) == 1 &&
	//							!Result_Image->eg_mat[neighbor.x][neighbor.y].valid &&
	//							!visited[neighbor.x][neighbor.y])
	//						{
	//							taskQueue.enqueue({ neighbor, current });  // 设置当前像素为新任务的父像素
	//							visited[neighbor.x][neighbor.y] = true;
	//							remainingTasks++;
	//						}
	//					}
	//				}
	//				else {
	//					visited[current.x][current.y] = false;
	//				}
	//				activeThreads--;
	//				remainingTasks--;  
	//			}
	//			else {
	//				if (remainingTasks.load() == 0 && activeThreads.load() == 0) {
	//					done = true;
	//					break;
	//				}
	//			}
	//		}
	//	};
	//	for (int i = 0; i < numThreads; ++i) {
	//		workers.emplace_back(workerFunc);
	//	}
	//	for (auto& worker : workers) {
	//		worker.join();
	//	}
	//	done = true;
	//}

	void DIC_algorithm_double::calculation_icgn_sind(
		Image2D_double* Ref_Image, Image2D_double* Cur_Image, Image2D_Result_double* Result_Image,
		std::vector<Pixel_2D_struct_double> Sind, Eigen::MatrixXd Cross_matrix, int Num_weight,
		int window_R, int Step, int search_R, double Min_corr, double Min_error, double stop_g,
		int max_iter, Window_Cross_type cross, Interpolation_method interp)
	{
		// 初始化参数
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
		int numThreads = std::thread::hardware_concurrency();
		if (numThreads == 0) numThreads = 16; // 默认使用16个线程
		std::vector<std::thread> workers;

		// 工作线程函数
		auto workerFunc = [&]() {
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
				Pixel_2D_struct_double current = task.current;
				Pixel_2D_struct_double parent = task.parent;

				if (Result_Image->need_stop)
				{
					return;
				}
				// 计算位移基于父像素
				double delta_x_neighbor = static_cast<double>(current.x - parent.x);
				double delta_y_neighbor = static_cast<double>(current.y - parent.y);

				// 更新位移
				Result_Image->eg_mat[current.x][current.y].Displace_pixel.x =
					Result_Image->eg_mat[parent.x][parent.y].Displace_pixel.x
					+ Result_Image->eg_mat[parent.x][parent.y].dvdp1 * delta_x_neighbor
					+ Result_Image->eg_mat[parent.x][parent.y].dvdp2 * delta_y_neighbor;

				Result_Image->eg_mat[current.x][current.y].Displace_pixel.y =
					Result_Image->eg_mat[parent.x][parent.y].Displace_pixel.y
					+ Result_Image->eg_mat[parent.x][parent.y].dudp1 * delta_x_neighbor
					+ Result_Image->eg_mat[parent.x][parent.y].dudp2 * delta_y_neighbor;

				// 复制梯度信息
				Result_Image->eg_mat[current.x][current.y].dudp1 = Result_Image->eg_mat[parent.x][parent.y].dudp1;
				Result_Image->eg_mat[current.x][current.y].dudp2 = Result_Image->eg_mat[parent.x][parent.y].dudp2;
				Result_Image->eg_mat[current.x][current.y].dvdp1 = Result_Image->eg_mat[parent.x][parent.y].dvdp1;
				Result_Image->eg_mat[current.x][current.y].dvdp2 = Result_Image->eg_mat[parent.x][parent.y].dvdp2;

				// 初始化有效性标记
				Result_Image->eg_mat[current.x][current.y].valid = false;
				Result_Image->eg_mat[current.x][current.y].valid_first = true;

				// 第一次计算
				calculation_icgn_pixel(Ref_Image, Cur_Image, Result_Image, current.x, current.y,
					Cross_matrix, Num_weight, window_R, search_R, Min_corr, Min_error, false, stop_g, max_iter, cross, interp);

				// 如果第一次计算无效且之前有效，重新计算
				if (!Result_Image->eg_mat[current.x][current.y].valid && Result_Image->before_mat[current.x][current.y].valid)
				{
					calculation_icgn_pixel(Ref_Image, Cur_Image, Result_Image, current.x, current.y,
						Cross_matrix, Num_weight, window_R, search_R, Min_corr, Min_error, true, stop_g, max_iter, cross, interp);
				}
				// 如果该点计算有效，加入队列
				if (Result_Image->eg_mat[current.x][current.y].valid)
				{
					std::vector<Pixel_2D_struct_double> neighbors = {
						Pixel_2D_struct_double{current.x - Step, current.y},
						Pixel_2D_struct_double{current.x + Step, current.y},
						Pixel_2D_struct_double{current.x, current.y - Step},
						Pixel_2D_struct_double{current.x, current.y + Step}
					};

					{
						std::lock_guard<std::mutex> lock(queueMutex);
						Result_Image->valid_points++;
						for (const auto& neighbor : neighbors)
						{
							if (neighbor.x >= 0 && neighbor.x < rows && neighbor.y >= 0 && neighbor.y < cols &&
								Ref_Image->mask_mat.eg_mat(neighbor.x, neighbor.y) == 1 &&
								!Result_Image->eg_mat[neighbor.x][neighbor.y].valid &&
								!visited[neighbor.x][neighbor.y])
							{
								taskQueue.push({ neighbor, current }); // 设置当前像素为新任务的父像素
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
	void DIC_algorithm_double::calculation_icgn_pixel(Image2D_double* Ref_Image, Image2D_double* Cur_Image, Image2D_Result_double* Result_Image
		, int point_x, int point_y, Eigen::MatrixXd Cross_matrix, int Num_weight,
		int window_R, int search_R, double Min_corr, double Min_error, bool use_befor, double stop_g, int max_iter,
		Window_Cross_type cross, Interpolation_method interp)

	{
		int ii = point_x;
		int jj = point_y;
		Result_Image->eg_mat[ii][jj].valid = false;
		double params[10] = { ii, jj,
							Result_Image->eg_mat[ii][jj].Displace_pixel.x, Result_Image->eg_mat[ii][jj].Displace_pixel.y
							, Result_Image->eg_mat[ii][jj].dvdp1, Result_Image->eg_mat[ii][jj].dvdp2,
							Result_Image->eg_mat[ii][jj].dudp1, Result_Image->eg_mat[ii][jj].dudp2, 0, std::numeric_limits<double>::max() };
		if (use_befor)
		{
			params[2] = Result_Image->before_mat[ii][jj].Displace_pixel.x;
			params[3] = Result_Image->before_mat[ii][jj].Displace_pixel.y;
			params[4] = Result_Image->before_mat[ii][jj].dvdp1;
			params[5] = Result_Image->before_mat[ii][jj].dvdp2;
			params[6] = Result_Image->before_mat[ii][jj].dudp1;
			params[7] = Result_Image->before_mat[ii][jj].dudp2;
		}
		int iter_now = 0;
		bool success = true;
		double F[6];
		double V[6];

		Eigen::MatrixXd New_cur_matrix = Eigen::MatrixXd::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXd Def_du = Eigen::MatrixXd::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXd Def_dv = Eigen::MatrixXd::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXd Def_dup1 = Eigen::MatrixXd::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXd Def_dup2 = Eigen::MatrixXd::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXd Def_dvp1 = Eigen::MatrixXd::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXd Def_dvp2 = Eigen::MatrixXd::Zero(window_R * 2 + 1, window_R * 2 + 1);

		auto duration2 = 0;
		auto duration3 = 0;
		auto duration4 = 0;
		double mean_value;
		double dev_value;
		double mean_ref = Ref_Image->hess_mat.at_hess(ii, jj).mean_val;
		double std_ref = Ref_Image->hess_mat.at_hess(ii, jj).dev_val;
		auto Fun = Ref_Image->hess_mat.at_hess(ii, jj).Hess_mat_inv;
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
				for (int qq = (jj - window_R); qq < (jj + window_R + 1); qq++)
				{
					int index_x = pp - ii + window_R;
					int index_y = qq - jj + window_R;
					double delta_x = pp - ii;
					double delta_y = qq - jj;
					if (Cross_matrix(index_x, index_y))
					{
						double tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y;
						double tran_y = qq + params[3] + params[6] * delta_x + params[7] * delta_y;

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
						double tran_x_delta = tran_x - (double)tran_x_floor;
						double tran_y_delta = tran_y - (double)tran_y_floor;
						if (tran_x_floor < 0 || tran_y_floor < 1 ||
							tran_x_floor >= Cur_Image->eg_mat.rows() || tran_y_floor >= Cur_Image->eg_mat.cols())
						{
							success = false;
							break;
						}

						if (!Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].valid)
						{
							success = false;
							break;
						}
						switch (interp)
						{
						case Neareast_Interpolation: 
						{
							New_cur_matrix(index_x, index_y) = Cur_Image->eg_mat(tran_x_floor, tran_y_floor);
						}
							break;
						case Liner_Interpolation:
						{
							F[1] = tran_x_delta;
							V[1] = tran_y_delta;
							New_cur_matrix(index_x, index_y) =
								(Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(0, 0) + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(0, 1) * V[1])
								+ (Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(1, 0) + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(1, 1) * V[1]) * F[1];
						}
							break;
						case Cubic_Interpolation:
						{
							F[1] = tran_x_delta;
							F[2] = F[1] * tran_x_delta;
							F[3] = F[2] * tran_x_delta;
							V[1] = tran_y_delta;
							V[2] = V[1] * tran_y_delta;
							V[3] = V[2] * tran_y_delta;
							New_cur_matrix(index_x, index_y) =
								(Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(0, 0) + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(0, 1) * V[1] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(0, 2) * V[2] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(0, 3) * V[3])
								+ (Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(1, 0) + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(1, 1) * V[1] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(1, 2) * V[2] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(1, 3) * V[3]) * F[1]
								+ (Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(2, 0) + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(2, 1) * V[1] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(2, 2) * V[2] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(2, 3) * V[3]) * F[2]
								+ (Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(3, 0) + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(3, 1) * V[1] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(3, 2) * V[2] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(3, 3) * V[3]) * F[3];
						}
							break;
						default:
						{
							F[1] = tran_x_delta;
							F[2] = F[1] * tran_x_delta;
							F[3] = F[2] * tran_x_delta;
							F[4] = F[3] * tran_x_delta;
							F[5] = F[4] * tran_x_delta;
							V[1] = tran_y_delta;
							V[2] = V[1] * tran_y_delta;
							V[3] = V[2] * tran_y_delta;
							V[4] = V[3] * tran_y_delta;
							V[5] = V[4] * tran_y_delta; 
							
							New_cur_matrix(index_x, index_y) = 
								(Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(0,0) + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(0, 1) * V[1] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(0, 2) * V[2] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(0, 3) * V[3] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(0, 4) * V[4] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(0, 5) * V[5])
								+ (Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(1, 0) + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(1, 1) * V[1] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(1, 2) * V[2] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(1, 3) * V[3] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(1, 4) * V[4] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(1, 5) * V[5]) * F[1]
								+ (Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(2, 0) + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(2, 1) * V[1] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(2, 2) * V[2] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(2, 3) * V[3] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(2, 4) * V[4] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(2, 5) * V[5]) * F[2]
								+ (Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(3, 0) + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(3, 1) * V[1] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(3, 2) * V[2] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(3, 3) * V[3] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(3, 4) * V[4] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(3, 5) * V[5]) * F[3]
								+ (Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(4, 0) + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(4, 1) * V[1] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(4, 2) * V[2] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(4, 3) * V[3] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(4, 4) * V[4] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(4, 5) * V[5]) * F[4]
								+ (Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(5, 0) + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(5, 1) * V[1] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(5, 2) * V[2] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(5, 3) * V[3] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(5, 4) * V[4] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(5, 5) * V[5]) * F[5];
						}
							break;
						}

						mean_value += New_cur_matrix(index_x, index_y);

						Def_dv(index_x, index_y) = Ref_Image->interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 0);
						Def_du(index_x, index_y) = Ref_Image->interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 1);
						Def_dvp1(index_x, index_y) = Ref_Image->interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 0) * delta_x;
						Def_dvp2(index_x, index_y) = Ref_Image->interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 0) * delta_y;
						Def_dup1(index_x, index_y) = Ref_Image->interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 1) * delta_x;
						Def_dup2(index_x, index_y) = Ref_Image->interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 1) * delta_y;
					}
				}
			}
			mean_value /= Num_weight;
			for (int pp = (ii - window_R); pp < (ii + window_R + 1); ++pp)
			{
				for (int qq = (jj - window_R); qq < (jj + window_R + 1); ++qq)
				{
					int index_x = pp - ii + window_R;
					int index_y = qq - jj + window_R;
					if (Cross_matrix(index_x, index_y))
					{
						dev_value += pow((New_cur_matrix(index_x, index_y) - mean_value), 2);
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
				success = false;
				break;
			}
			Eigen::MatrixXd grad_cof = Eigen::MatrixXd::Zero(6, 1);
			params[8] = 0;
			for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
			{
				for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
				{
					int index_x = pp - ii + window_R;
					int index_y = qq - jj + window_R;
					if (Cross_matrix(index_x, index_y))
					{
						double norm_diff = (Ref_Image->eg_mat(pp, qq) - mean_ref)
							* std_ref
							- (New_cur_matrix(index_x, index_y) - mean_value) * dev_value;
						grad_cof(0) += norm_diff * Def_dv(index_x, index_y);
						grad_cof(1) += norm_diff * Def_du(index_x, index_y);
						grad_cof(2) += norm_diff * Def_dvp1(index_x, index_y);
						grad_cof(3) += norm_diff * Def_dvp2(index_x, index_y);
						grad_cof(4) += norm_diff * Def_dup1(index_x, index_y);
						grad_cof(5) += norm_diff * Def_dup2(index_x, index_y);
						params[8] += pow(norm_diff, 2);
					}
				}
			}
			for (int ss = 0; ss < 6; ss++)
			{
				grad_cof(ss) = -2 * grad_cof(ss) * std_ref;
			}
			Eigen::MatrixXd  delta_params = Fun * grad_cof;
			double window_R2 = window_R * window_R;
			double window_R4 = window_R2 * window_R2;
			params[9] = sqrt(delta_params(0) * delta_params(0) + delta_params(1) * delta_params(1) + delta_params(2) * delta_params(2) * window_R2
				+ delta_params(3) * delta_params(3) * window_R2 + delta_params(4) * delta_params(4) * window_R2 + delta_params(5) * delta_params(5)* window_R2);
			double denominator = delta_params(5) + delta_params(2) + delta_params(5) * delta_params(2) - delta_params(4) * delta_params(3) + 1;
			if (denominator == 0)
			{
				success = false;
				break;
			}
			double add_v = params[2];
			double add_u = params[3];
			double add_dvp1 = params[4];
			double add_dvp2 = params[5];
			double add_dup1 = params[6];
			double add_dup2 = params[7];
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
			double sum_mm = 0;
			double sum_r = 0;
			double sum_c = 0;
			for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
			{
				for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
				{
					int index_x = pp - ii + window_R;
					int index_y = qq - jj + window_R;
					double delta_x = pp - ii;
					double delta_y = qq - jj;
					if (Cross_matrix(index_x, index_y))
					{
						double mean_value = New_cur_matrix.mean();
						double sub_ref = Ref_Image->eg_mat(pp, qq) - mean_ref;
						double sub_cur = New_cur_matrix(index_x, index_y) - mean_value;
						sum_mm += sub_ref * sub_cur;
						sum_r += sub_ref * sub_ref;
						sum_c += sub_cur * sub_cur;
					}
				}
			}
			if (sum_r * sum_c != 0)
			{
				double ncc = sum_mm / sqrt(sum_r * sum_c);
				if (ncc > Min_error)
				{
					Result_Image->eg_mat[ii][jj].Cur_pixel.x = ii + params[2];
					Result_Image->eg_mat[ii][jj].Cur_pixel.y = jj + params[3];
					Result_Image->eg_mat[ii][jj].Displace_pixel.x = params[2];
					Result_Image->eg_mat[ii][jj].Displace_pixel.y = params[3];
					Result_Image->eg_mat[ii][jj].dvdp1 = params[4];
					Result_Image->eg_mat[ii][jj].dvdp2 = params[5];
					Result_Image->eg_mat[ii][jj].dudp1 = params[6];
					Result_Image->eg_mat[ii][jj].dudp2 = params[7];
					Result_Image->eg_mat[ii][jj].C_LS = params[8];
					Result_Image->eg_mat[ii][jj].NCC = ncc;
					Result_Image->eg_mat[ii][jj].grad = params[9];
					Result_Image->eg_mat[ii][jj].iter = iter_now;
					Result_Image->eg_mat[ii][jj].C_LS_ABS = sqrt(params[8] / Num_weight);
					Result_Image->eg_mat[ii][jj].valid = true;
				}
				else
				{
					Result_Image->eg_mat[ii][jj].NCC = ncc;
					Result_Image->eg_mat[ii][jj].error_type = DIC_failed_type::Out_of_icgn_error;
				}
			}
			else
			{
				Result_Image->eg_mat[ii][jj].error_type = DIC_failed_type::No_texture;
			}
		}
		else
		{
			Result_Image->eg_mat[ii][jj].error_type = DIC_failed_type::Out_of_borded;
		}
	}

	void DIC_algorithm_double::calculation_icgn_sind2(
		Image2D_double* Ref_Image, Image2D_double* Cur_Image, Image2D_Result_double* Result_Image,
		std::vector<Pixel_2D_struct_double> Sind, Eigen::MatrixXd Cross_matrix, int Num_weight,
		int window_R, int Step, int search_R, double Min_corr, double Min_error, double stop_g,
		int max_iter, Window_Cross_type cross, Interpolation_method interp)
	{
		// 初始化参数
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
		int numThreads = std::thread::hardware_concurrency();
		if (numThreads == 0) numThreads = 16; // 默认使用16个线程
		std::vector<std::thread> workers;

		// 工作线程函数
		auto workerFunc = [&]() {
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
				Pixel_2D_struct_double current = task.current;
				Pixel_2D_struct_double parent = task.parent;

				if (Result_Image->need_stop)
				{
					return;
				}
				// 计算位移基于父像素
				double delta_x_neighbor = static_cast<double>(current.x - parent.x);
				double delta_y_neighbor = static_cast<double>(current.y - parent.y);

				// 更新位移
				Result_Image->eg_mat[current.x][current.y].Displace_pixel.x =
					Result_Image->eg_mat[parent.x][parent.y].Displace_pixel.x
					+ Result_Image->eg_mat[parent.x][parent.y].dvdp1 * delta_x_neighbor
					+ Result_Image->eg_mat[parent.x][parent.y].dvdp2 * delta_y_neighbor;

				Result_Image->eg_mat[current.x][current.y].Displace_pixel.y =
					Result_Image->eg_mat[parent.x][parent.y].Displace_pixel.y
					+ Result_Image->eg_mat[parent.x][parent.y].dudp1 * delta_x_neighbor
					+ Result_Image->eg_mat[parent.x][parent.y].dudp2 * delta_y_neighbor;

				// 复制梯度信息
				Result_Image->eg_mat[current.x][current.y].dudp1 = Result_Image->eg_mat[parent.x][parent.y].dudp1;
				Result_Image->eg_mat[current.x][current.y].dudp2 = Result_Image->eg_mat[parent.x][parent.y].dudp2;
				Result_Image->eg_mat[current.x][current.y].dvdp1 = Result_Image->eg_mat[parent.x][parent.y].dvdp1;
				Result_Image->eg_mat[current.x][current.y].dvdp2 = Result_Image->eg_mat[parent.x][parent.y].dvdp2;

				// 初始化有效性标记
				Result_Image->eg_mat[current.x][current.y].valid = false;
				Result_Image->eg_mat[current.x][current.y].valid_first = true;

				// 第一次计算
				calculation_icgn_pixel2(Ref_Image, Cur_Image, Result_Image, current.x, current.y,
					Cross_matrix, Num_weight, window_R, search_R, Min_corr, Min_error, false, stop_g, max_iter, cross, interp);

				// 如果第一次计算无效且之前有效，重新计算
				if (!Result_Image->eg_mat[current.x][current.y].valid && Result_Image->before_mat[current.x][current.y].valid)
				{
					calculation_icgn_pixel2(Ref_Image, Cur_Image, Result_Image, current.x, current.y,
						Cross_matrix, Num_weight, window_R, search_R, Min_corr, Min_error, true, stop_g, max_iter, cross, interp);
				}
				// 如果该点计算有效，加入队列
				if (Result_Image->eg_mat[current.x][current.y].valid)
				{
					std::vector<Pixel_2D_struct_double> neighbors = {
						Pixel_2D_struct_double{current.x - Step, current.y},
						Pixel_2D_struct_double{current.x + Step, current.y},
						Pixel_2D_struct_double{current.x, current.y - Step},
						Pixel_2D_struct_double{current.x, current.y + Step}
					};

					{
						std::lock_guard<std::mutex> lock(queueMutex);
						Result_Image->valid_points++;
						for (const auto& neighbor : neighbors)
						{
							if (neighbor.x >= 0 && neighbor.x < rows && neighbor.y >= 0 && neighbor.y < cols &&
								Ref_Image->mask_mat.eg_mat(neighbor.x, neighbor.y) == 1 &&
								!Result_Image->eg_mat[neighbor.x][neighbor.y].valid &&
								!visited[neighbor.x][neighbor.y])
							{
								taskQueue.push({ neighbor, current }); // 设置当前像素为新任务的父像素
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

	void DIC_algorithm_double::calculation_icgn_pixel2(Image2D_double* Ref_Image, Image2D_double* Cur_Image, Image2D_Result_double* Result_Image
		, int point_x, int point_y, Eigen::MatrixXd Cross_matrix, int Num_weight,
		int window_R, int search_R, double Min_corr, double Min_error, bool use_befor, double stop_g, int max_iter,
		Window_Cross_type cross, Interpolation_method interp)

	{
		int ii = point_x;
		int jj = point_y;
		Result_Image->eg_mat[ii][jj].valid = false;
		double params[16] = { ii, jj,
							Result_Image->eg_mat[ii][jj].Displace_pixel.x, Result_Image->eg_mat[ii][jj].Displace_pixel.y
							, Result_Image->eg_mat[ii][jj].dvdp1, Result_Image->eg_mat[ii][jj].dvdp2, Result_Image->eg_mat[ii][jj].dvdp3, Result_Image->eg_mat[ii][jj].dvdp4, Result_Image->eg_mat[ii][jj].dvdp5,
							Result_Image->eg_mat[ii][jj].dudp1, Result_Image->eg_mat[ii][jj].dudp2, Result_Image->eg_mat[ii][jj].dudp3, Result_Image->eg_mat[ii][jj].dudp4, Result_Image->eg_mat[ii][jj].dudp5
							, 0, std::numeric_limits<double>::max() };
		if (use_befor)
		{
			params[2] = Result_Image->before_mat[ii][jj].Displace_pixel.x;
			params[3] = Result_Image->before_mat[ii][jj].Displace_pixel.y;
			params[4] = Result_Image->before_mat[ii][jj].dvdp1;
			params[5] = Result_Image->before_mat[ii][jj].dvdp2;
			params[6] = Result_Image->before_mat[ii][jj].dvdp3;
			params[7] = Result_Image->before_mat[ii][jj].dvdp4;
			params[8] = Result_Image->before_mat[ii][jj].dvdp5;
			params[9] = Result_Image->before_mat[ii][jj].dudp1;
			params[10] = Result_Image->before_mat[ii][jj].dudp2;
			params[11] = Result_Image->before_mat[ii][jj].dudp3;
			params[12] = Result_Image->before_mat[ii][jj].dudp4;
			params[13] = Result_Image->before_mat[ii][jj].dudp5;
		}
		int iter_now = 0;
		bool success = true;
		double F[6];
		double V[6];

		Eigen::MatrixXd New_cur_matrix = Eigen::MatrixXd::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXd Def_du = Eigen::MatrixXd::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXd Def_dv = Eigen::MatrixXd::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXd Def_dup1 = Eigen::MatrixXd::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXd Def_dup2 = Eigen::MatrixXd::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXd Def_dup3 = Eigen::MatrixXd::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXd Def_dup4 = Eigen::MatrixXd::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXd Def_dup5 = Eigen::MatrixXd::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXd Def_dvp1 = Eigen::MatrixXd::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXd Def_dvp2 = Eigen::MatrixXd::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXd Def_dvp3 = Eigen::MatrixXd::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXd Def_dvp4 = Eigen::MatrixXd::Zero(window_R * 2 + 1, window_R * 2 + 1);
		Eigen::MatrixXd Def_dvp5 = Eigen::MatrixXd::Zero(window_R * 2 + 1, window_R * 2 + 1);

		double mean_value;
		double dev_value;

		double mean_ref = Ref_Image->hess_mat.at_hess2(ii, jj).mean_val;
		double std_ref = Ref_Image->hess_mat.at_hess2(ii, jj).dev_val;
		auto Fun = Ref_Image->hess_mat.at_hess2(ii, jj).Hess_mat_inv;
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
				for (int qq = (jj - window_R); qq < (jj + window_R + 1); qq++)
				{
					int index_x = pp - ii + window_R;
					int index_y = qq - jj + window_R;
					double delta_x = pp - ii;
					double delta_y = qq - jj;
					if (Cross_matrix(index_x, index_y))
					{
						double tran_x = pp + params[2] + params[4] * delta_x + params[5] * delta_y + params[6] * delta_x * delta_x * 0.5 + params[7] * delta_x * delta_y + params[8] * delta_y * delta_y * 0.5;
						double tran_y = qq + params[3] + params[9] * delta_x + params[10] * delta_y + params[11] * delta_x * delta_x * 0.5 + params[12] * delta_x * delta_y + params[13] * delta_y * delta_y * 0.5;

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
						double tran_x_delta = tran_x - (double)tran_x_floor;
						double tran_y_delta = tran_y - (double)tran_y_floor;
						if (tran_x_floor < 0 || tran_y_floor < 1 ||
							tran_x_floor >= Cur_Image->eg_mat.rows() || tran_y_floor >= Cur_Image->eg_mat.cols())
						{
							success = false;
							break;
						}

						if (!Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].valid)
						{
							success = false;
							break;
						}
						switch (interp)
						{
						case Neareast_Interpolation:
						{
							New_cur_matrix(index_x, index_y) = Cur_Image->eg_mat(tran_x_floor, tran_y_floor);
						}
						break;
						case Liner_Interpolation:
						{
							F[1] = tran_x_delta;
							V[1] = tran_y_delta;
							New_cur_matrix(index_x, index_y) =
								(Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(0, 0) + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(0, 1) * V[1])
								+ (Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(1, 0) + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(1, 1) * V[1]) * F[1];
						}
						break;
						case Cubic_Interpolation:
						{
							F[1] = tran_x_delta;
							F[2] = F[1] * tran_x_delta;
							F[3] = F[2] * tran_x_delta;
							V[1] = tran_y_delta;
							V[2] = V[1] * tran_y_delta;
							V[3] = V[2] * tran_y_delta;
							New_cur_matrix(index_x, index_y) =
								(Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(0, 0) + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(0, 1) * V[1] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(0, 2) * V[2] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(0, 3) * V[3])
								+ (Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(1, 0) + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(1, 1) * V[1] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(1, 2) * V[2] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(1, 3) * V[3]) * F[1]
								+ (Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(2, 0) + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(2, 1) * V[1] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(2, 2) * V[2] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(2, 3) * V[3]) * F[2]
								+ (Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(3, 0) + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(3, 1) * V[1] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(3, 2) * V[2] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(3, 3) * V[3]) * F[3];
						}
						break;
						default:
						{
							F[1] = tran_x_delta;
							F[2] = F[1] * tran_x_delta;
							F[3] = F[2] * tran_x_delta;
							F[4] = F[3] * tran_x_delta;
							F[5] = F[4] * tran_x_delta;
							V[1] = tran_y_delta;
							V[2] = V[1] * tran_y_delta;
							V[3] = V[2] * tran_y_delta;
							V[4] = V[3] * tran_y_delta;
							V[5] = V[4] * tran_y_delta;

							New_cur_matrix(index_x, index_y) =
								(Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(0, 0) + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(0, 1) * V[1] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(0, 2) * V[2] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(0, 3) * V[3] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(0, 4) * V[4] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(0, 5) * V[5])
								+ (Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(1, 0) + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(1, 1) * V[1] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(1, 2) * V[2] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(1, 3) * V[3] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(1, 4) * V[4] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(1, 5) * V[5]) * F[1]
								+ (Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(2, 0) + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(2, 1) * V[1] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(2, 2) * V[2] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(2, 3) * V[3] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(2, 4) * V[4] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(2, 5) * V[5]) * F[2]
								+ (Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(3, 0) + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(3, 1) * V[1] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(3, 2) * V[2] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(3, 3) * V[3] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(3, 4) * V[4] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(3, 5) * V[5]) * F[3]
								+ (Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(4, 0) + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(4, 1) * V[1] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(4, 2) * V[2] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(4, 3) * V[3] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(4, 4) * V[4] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(4, 5) * V[5]) * F[4]
								+ (Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(5, 0) + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(5, 1) * V[1] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(5, 2) * V[2] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(5, 3) * V[3] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(5, 4) * V[4] + Cur_Image->interpcoef_mat.eg_mat[tran_x_floor][tran_y_floor].InterpCoef_mat(5, 5) * V[5]) * F[5];
						}
						break;
						}

						mean_value += New_cur_matrix(index_x, index_y);

						Def_dv(index_x, index_y) = Ref_Image->interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 0);
						Def_du(index_x, index_y) = Ref_Image->interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 1);
						Def_dvp1(index_x, index_y) = Ref_Image->interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 0) * delta_x;
						Def_dvp2(index_x, index_y) = Ref_Image->interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 0) * delta_y;
						Def_dvp3(index_x, index_y) = Def_dvp1(index_x, index_y) * delta_x * 0.5;
						Def_dvp4(index_x, index_y) = Def_dvp1(index_x, index_y) * delta_y;
						Def_dvp5(index_x, index_y) = Def_dvp2(index_x, index_y) * delta_y * 0.5;
						Def_dup1(index_x, index_y) = Ref_Image->interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 1) * delta_x;
						Def_dup2(index_x, index_y) = Ref_Image->interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 1) * delta_y;
						Def_dup3(index_x, index_y) = Def_dup1(index_x, index_y) * delta_x * 0.5;
						Def_dup4(index_x, index_y) = Def_dup1(index_x, index_y) * delta_y;
						Def_dup5(index_x, index_y) = Def_dup2(index_x, index_y) * delta_y * 0.5;
					}
				}
			}
			mean_value /= Num_weight;
			for (int pp = (ii - window_R); pp < (ii + window_R + 1); ++pp)
			{
				for (int qq = (jj - window_R); qq < (jj + window_R + 1); ++qq)
				{
					int index_x = pp - ii + window_R;
					int index_y = qq - jj + window_R;
					if (Cross_matrix(index_x, index_y))
					{
						dev_value += pow((New_cur_matrix(index_x, index_y) - mean_value), 2);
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
				success = false;
				break;
			}
			Eigen::MatrixXd grad_cof = Eigen::MatrixXd::Zero(12, 1);
			params[14] = 0;
			for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
			{
				for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
				{
					int index_x = pp - ii + window_R;
					int index_y = qq - jj + window_R;
					if (Cross_matrix(index_x, index_y))
					{
						double norm_diff = (Ref_Image->eg_mat(pp, qq) - mean_ref)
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
			for (int ss = 0; ss < 12; ss++)
			{
				grad_cof(ss) = -2 * grad_cof(ss) * std_ref;
			}
			Eigen::MatrixXd  delta_params = Fun * grad_cof;
			double window_R2 = window_R * window_R;
			double window_R4 = window_R2 * window_R2;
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
			Eigen::MatrixXd P_now = Eigen::MatrixXd::Zero(6, 6);
			Eigen::MatrixXd P_delta = Eigen::MatrixXd::Zero(6, 6);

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

			Eigen::MatrixXd X_now = Eigen::MatrixXd::Zero(6, 6);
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
			double sum_mm = 0;
			double sum_r = 0;
			double sum_c = 0;
			for (int pp = (ii - window_R); pp <= (ii + window_R); pp++)
			{
				for (int qq = (jj - window_R); qq <= (jj + window_R); qq++)
				{
					int index_x = pp - ii + window_R;
					int index_y = qq - jj + window_R;
					double delta_x = pp - ii;
					double delta_y = qq - jj;
					if (Cross_matrix(index_x, index_y))
					{
						double mean_value = New_cur_matrix.mean();
						double sub_ref = Ref_Image->eg_mat(pp, qq) - mean_ref;
						double sub_cur = New_cur_matrix(index_x, index_y) - mean_value;
						sum_mm += sub_ref * sub_cur;
						sum_r += sub_ref * sub_ref;
						sum_c += sub_cur * sub_cur;
					}
				}
			}
			if (sum_r * sum_c != 0)
			{
				double ncc = sum_mm / sqrt(sum_r * sum_c);
				if (ncc > Min_error)
				{
					Result_Image->eg_mat[ii][jj].Cur_pixel.x = ii + params[2];
					Result_Image->eg_mat[ii][jj].Cur_pixel.y = jj + params[3];
					Result_Image->eg_mat[ii][jj].Displace_pixel.x = params[2];
					Result_Image->eg_mat[ii][jj].Displace_pixel.y = params[3];
					Result_Image->eg_mat[ii][jj].dvdp1 = params[4];
					Result_Image->eg_mat[ii][jj].dvdp2 = params[5];
					Result_Image->eg_mat[ii][jj].dvdp3 = params[6];
					Result_Image->eg_mat[ii][jj].dvdp4 = params[7];
					Result_Image->eg_mat[ii][jj].dvdp5 = params[8];
					Result_Image->eg_mat[ii][jj].dudp1 = params[9];
					Result_Image->eg_mat[ii][jj].dudp2 = params[10];
					Result_Image->eg_mat[ii][jj].dudp3 = params[11];
					Result_Image->eg_mat[ii][jj].dudp4 = params[12];
					Result_Image->eg_mat[ii][jj].dudp5 = params[13];
					Result_Image->eg_mat[ii][jj].C_LS = params[14];
					Result_Image->eg_mat[ii][jj].NCC = ncc;
					Result_Image->eg_mat[ii][jj].grad = params[15];
					Result_Image->eg_mat[ii][jj].iter = iter_now;
					Result_Image->eg_mat[ii][jj].C_LS_ABS = sqrt(params[14] / Num_weight);
					Result_Image->eg_mat[ii][jj].valid = true;
				}
				else
				{
					Result_Image->eg_mat[ii][jj].NCC = ncc;
					Result_Image->eg_mat[ii][jj].error_type = DIC_failed_type::Out_of_icgn_error;
				}
			}
			else
			{
				Result_Image->eg_mat[ii][jj].error_type = DIC_failed_type::No_texture;
			}
		}
		else
		{
			Result_Image->eg_mat[ii][jj].error_type = DIC_failed_type::Out_of_borded;
		}
	}

	void DIC_algorithm_double::calculation_strain_pixel(Image2D_Result_double* Result_Image, int Strain_r, int Interval)
	{
		int Search_R = Strain_r / Interval;
		Search_R = Search_R < 1 ? 1 : Search_R;

		// Parallelize the outer loops with OpenMP
#pragma omp parallel// for collapse(2) schedule(dynamic)
		for (int ii = 0; ii < Result_Image->height; ii = ii + Interval)
		{
			if (Result_Image->need_stop)
			{
				break;
			}
			for (int jj = 0; jj < Result_Image->width; jj = jj + Interval)
			{
				if (Result_Image->need_stop)
				{
					break;
				}
				// Each thread has its own private copy of these vectors
				std::vector<double> x_pixel;
				std::vector<double> y_pixel;
				std::vector<double> u_pixel;
				std::vector<double> v_pixel;

				for (int pp = -Search_R; pp < Search_R + 1; pp++)
				{
					for (int qq = -Search_R; qq < Search_R + 1; qq++)
					{
						if ((ii + pp * Interval) >= 0 && (jj + qq * Interval) >= 0 &&
							(ii + pp * Interval) < Result_Image->height && (jj + qq * Interval) < Result_Image->width)
						{
							if (Result_Image->eg_mat[ii + pp * Interval][jj + qq * Interval].valid)
							{
								x_pixel.push_back(pp * Interval);
								y_pixel.push_back(qq * Interval);
								u_pixel.push_back(Result_Image->eg_mat[ii + pp * Interval][jj + qq * Interval].Displace_pixel.x);
								v_pixel.push_back(Result_Image->eg_mat[ii + pp * Interval][jj + qq * Interval].Displace_pixel.y);
							}
						}
					}
				}

				if (x_pixel.size() > (0.8 * (2 * (double)Search_R + 1.0) * (2 * (double)Search_R + 1.0)))
				{
					// Construct matrices A, Y1, and Y2
					Eigen::MatrixXd A(x_pixel.size(), 3);
					Eigen::VectorXd Y1(x_pixel.size());
					Eigen::VectorXd Y2(x_pixel.size());

					for (int ps = 0; ps < x_pixel.size(); ps++)
					{
						A(ps, 0) = 1;
						A(ps, 1) = x_pixel[ps];
						A(ps, 2) = y_pixel[ps];
						Y1(ps) = u_pixel[ps];
						Y2(ps) = v_pixel[ps];
					}

					// Solve using SVD
					Eigen::MatrixXd AAT = A.transpose() * A;
					AAT = AAT.inverse() * A.transpose();
					Eigen::MatrixXd X1 = AAT * (Y1);
					Eigen::MatrixXd X2 = AAT * (Y2);

					Eigen::MatrixXd P1 = A * X1 - Y1;
					Eigen::MatrixXd P2 = A * X2 - Y2;
					Result_Image->eg_mat[ii][jj].Exx = 10e6 * (X1(1) + 0.5 * X1(1) * X1(1) + 0.5 * X2(1) * X2(1));
					Result_Image->eg_mat[ii][jj].Eyy = 10e6 * (X2(2) + 0.5 * X1(2) * X1(2) + 0.5 * X2(2) * X2(2));
					Result_Image->eg_mat[ii][jj].Exy = 10e6 * (0.5 * (X1(2) + X2(1) + X1(1) * X1(2) + X2(1) * X2(2)));
					double pe1 = P1.cwiseAbs().mean();
					double pe2 = P2.cwiseAbs().mean();
					Result_Image->eg_mat[ii][jj].valid_e = true;
					Result_Image->eg_mat[ii][jj].error_e = pe1 > pe2 ? pe1 : pe2;

					// Compute strain components

					//Result_Image->eg_mat[ii][jj].Exx = P1.cwiseAbs().mean();
					//Result_Image->eg_mat[ii][jj].Eyy = P2.cwiseAbs().mean();
					//Result_Image->eg_mat[ii][jj].Exy = 10e6 * (0.5 * (X1(2) + X2(1) + X1(1) * X1(2) + X2(1) * X2(2)));

				}
			}
		}
	}
	void DIC_algorithm_double::calculation_strain_pixel_3d(Image3D_Result_double* Result_Image, int Strain_r, int Interval)
	{
//		int Search_R = Strain_r / Interval;
//		Search_R = Search_R < 1 ? 1 : Search_R;
//
//		// Parallelize the outer loops with OpenMP
//#pragma omp parallel for collapse(2) schedule(dynamic)
//		for (int ii = 0; ii < Result_Image->height; ii = ii + Interval)
//		{
//			if (Result_Image->need_stop)
//			{
//				break;
//			}
//			for (int jj = 0; jj < Result_Image->width; jj = jj + Interval)
//			{
//				if (Result_Image->need_stop)
//				{
//					break;
//				}
//				// Each thread has its own private copy of these vectors
//				std::vector<double> x_pixel;
//				std::vector<double> y_pixel;
//				std::vector<double> u_pixel;
//				std::vector<double> v_pixel;
//
//				for (int pp = -Search_R; pp < Search_R + 1; pp++)
//				{
//					for (int qq = -Search_R; qq < Search_R + 1; qq++)
//					{
//						if ((ii + pp * Interval) >= 0 && (jj + qq * Interval) >= 0 &&
//							(ii + pp * Interval) < Result_Image->height && (jj + qq * Interval) < Result_Image->width)
//						{
//							if (Result_Image->eg_mat[ii + pp * Interval][jj + qq * Interval].valid)
//							{
//								x_pixel.push_back(pp * Interval);
//								y_pixel.push_back(qq * Interval);
//								u_pixel.push_back(Result_Image->eg_mat[ii + pp * Interval][jj + qq * Interval].Displace_pixel.x);
//								v_pixel.push_back(Result_Image->eg_mat[ii + pp * Interval][jj + qq * Interval].Displace_pixel.y);
//							}
//						}
//					}
//				}
//
//				if (x_pixel.size() > (0.8 * (2 * (double)Search_R + 1.0) * (2 * (double)Search_R + 1.0)))
//				{
//					// Construct matrices A, Y1, and Y2
//					Eigen::MatrixXd A(x_pixel.size(), 3);
//					Eigen::VectorXd Y1(x_pixel.size());
//					Eigen::VectorXd Y2(x_pixel.size());
//
//					for (int ps = 0; ps < x_pixel.size(); ps++)
//					{
//						A(ps, 0) = 1;
//						A(ps, 1) = x_pixel[ps];
//						A(ps, 2) = y_pixel[ps];
//						Y1(ps) = u_pixel[ps];
//						Y2(ps) = v_pixel[ps];
//					}
//
//					// Solve using SVD
//					Eigen::MatrixXd AAT = A.transpose() * A;
//					AAT = AAT.inverse() * A.transpose();
//					Eigen::MatrixXd X1 = AAT * (Y1);
//					Eigen::MatrixXd X2 = AAT * (Y2);
//
//					Eigen::MatrixXd P1 = A * X1 - Y1;
//					Eigen::MatrixXd P2 = A * X2 - Y2;
//					Result_Image->eg_mat[ii][jj].Exx = 10e6 * (X1(1) + 0.5 * X1(1) * X1(1) + 0.5 * X2(1) * X2(1));
//					Result_Image->eg_mat[ii][jj].Eyy = 10e6 * (X2(2) + 0.5 * X1(2) * X1(2) + 0.5 * X2(2) * X2(2));
//					Result_Image->eg_mat[ii][jj].Exy = 10e6 * (0.5 * (X1(2) + X2(1) + X1(1) * X1(2) + X2(1) * X2(2)));
//					double pe1 = P1.cwiseAbs().mean();
//					double pe2 = P2.cwiseAbs().mean();
//					Result_Image->eg_mat[ii][jj].valid_e = true;
//					Result_Image->eg_mat[ii][jj].error_e = pe1 > pe2 ? pe1 : pe2;
//
//					// Compute strain components
//
//					//Result_Image->eg_mat[ii][jj].Exx = P1.cwiseAbs().mean();
//					//Result_Image->eg_mat[ii][jj].Eyy = P2.cwiseAbs().mean();
//					//Result_Image->eg_mat[ii][jj].Exy = 10e6 * (0.5 * (X1(2) + X2(1) + X1(1) * X1(2) + X2(1) * X2(2)));
//
//				}
//			}
//		}
	}
	std::vector<Point_2D_struct_double> DIC_algorithm_double::Gen_Undistort_pixel(
		std::vector<Point_2D_struct_double>& Pixel,
		std::vector<Camera_params>& cameras,
		int camera_number)
	{

		std::vector<Point_2D_struct_double> undistorted_pixels;
		undistorted_pixels.reserve(Pixel.size());

		const int max_iterations = 10;
		const double epsilon = 1e-6;

		for (int ps = 0; ps < camera_number; ps++)
		{
			auto pt= Pixel[ps];
			const Camera_params& cam = cameras[ps];
			const Camera_params_I& I = cam.I;
			const Camera_params_DIS_K& K = cam.Dis_K;
			const Camera_params_DIS_P& P = cam.Dis_P;

			double x_distorted = (pt.x - I.cx) / I.fx;
			double y_distorted = (pt.y - I.cy) / I.fy;

			double x_undistorted = x_distorted;
			double y_undistorted = y_distorted;

			for (int iter = 0; iter < max_iterations; ++iter)
			{
				double r2 = x_undistorted * x_undistorted + y_undistorted * y_undistorted;
				double r4 = r2 * r2;
				double r6 = r4 * r2;

				double radial_num = 1.0 + K.k1 * r2 + K.k2 * r4 + K.k3 * r6;
				double radial_den = 1.0 + K.k4 * r2 + K.k5 * r4 + K.k6 * r6;
				double radial = radial_num / radial_den;

				// Tangential distortion
				double delta_x = 2.0 * P.p1 * x_undistorted * y_undistorted + P.p2 * (r2 + 2.0 * x_undistorted * x_undistorted);
				double delta_y = P.p1 * (r2 + 2.0 * y_undistorted * y_undistorted) + 2.0 * P.p2 * x_undistorted * y_undistorted;

				// Compute the distorted coordinates based on current undistorted estimates
				double x_projected = x_undistorted * radial + delta_x;
				double y_projected = y_undistorted * radial + delta_y;

				// Compute the difference between observed distorted coordinates and projected ones
				double dx = x_distorted - x_projected;
				double dy = y_distorted - y_projected;

				// Update the undistorted estimates
				x_undistorted += dx;
				y_undistorted += dy;

				// Check for convergence
				if (std::abs(dx) < epsilon && std::abs(dy) < epsilon)
				{
					break;
				}
			}

			// Step 3: Denormalize the undistorted coordinates back to pixel space
			double u_undistorted = x_undistorted * I.fx + I.cx;
			double v_undistorted = y_undistorted * I.fy + I.cy;

			undistorted_pixels.emplace_back(Point_2D_struct_double(static_cast<double>(u_undistorted),
				static_cast<double>(v_undistorted)));
		}
		return undistorted_pixels;
	}

	Point_3D_struct_double DIC_algorithm_double::cal_xyz_from_uv_in_Ncam(std::vector< Point_2D_struct_double> pixel_Now, std::vector<Eigen::MatrixXd> Proj)
	{
		int N = pixel_Now.size();
		Eigen::MatrixXd A = Eigen::MatrixXd::Zero(N * 2, 3);
		Eigen::MatrixXd B = Eigen::MatrixXd::Zero(N * 2, 1);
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
		Eigen::Vector3d XYZ = A.bdcSvd(Eigen::ComputeThinU | Eigen::ComputeThinV).solve(B);
		Point_3D_struct_double Pointxyz;
		Pointxyz.x = XYZ(0);
		Pointxyz.y = XYZ(1);
		Pointxyz.z = XYZ(2);
		return Pointxyz;
	}
}
