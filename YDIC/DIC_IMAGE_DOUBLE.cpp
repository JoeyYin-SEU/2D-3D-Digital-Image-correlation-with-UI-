#include "DIC_IMAGE_DOUBLE.h"
namespace DIC_DOUBLE
{
	//Result2D mat
	Image2D_Result_double::Image2D_Result_double()
	{
		eg_mat = nullptr;
		before_mat = nullptr;
	}
	Image2D_Result_double::Image2D_Result_double(int width, int height)
	{
		eg_mat = nullptr;
		DIC_Result_2D_struct_double a;
		DIC_Result_2D_struct_double* ptr1d = (DIC_Result_2D_struct_double*)calloc(width * height
			, sizeof(DIC_Result_2D_struct_double));
		eg_mat = (DIC_Result_2D_struct_double**)malloc(height * sizeof(DIC_Result_2D_struct_double*));

		for (int i = 0; i < height; i++)
		{
			eg_mat[i] = ptr1d + i * width;
		}

		before_mat = nullptr;
		DIC_Result_before_function_struct_double* ptr1dbf = (DIC_Result_before_function_struct_double*)calloc(width * height
			, sizeof(Hess_struct_double));
		before_mat = (DIC_Result_before_function_struct_double**)malloc(height * sizeof(DIC_Result_before_function_struct_double*));

		for (int i = 0; i < height; i++)
		{
			before_mat[i] = ptr1dbf + i * width;
		}


		this->width = width;
		this->height = height;
	}
	void Image2D_Result_double::set(int width, int height)
	{
		eg_mat = nullptr;
		DIC_Result_2D_struct_double* ptr1d = (DIC_Result_2D_struct_double*)calloc(width * height
			, sizeof(DIC_Result_2D_struct_double));
		eg_mat = (DIC_Result_2D_struct_double**)malloc(height * sizeof(DIC_Result_2D_struct_double*));

		for (int i = 0; i < height; i++)
		{
			eg_mat[i] = ptr1d + i * width;
		}

		before_mat = nullptr;
		DIC_Result_before_function_struct_double* ptr1dbf = (DIC_Result_before_function_struct_double*)calloc(width * height
			, sizeof(DIC_Result_before_function_struct_double));
		before_mat = (DIC_Result_before_function_struct_double**)malloc(height * sizeof(DIC_Result_before_function_struct_double*));

		for (int i = 0; i < height; i++)
		{
			before_mat[i] = ptr1dbf + i * width;
		}


		this->width = width;
		this->height = height;
	}
	double Image2D_Result_double::check_valid(int x, int y, int mode, double th)
	{
		if (eg_mat == nullptr)
			return NAN;
		if (x >= height || x < 0 || y >= width || y < 0)
			return NAN;
		if(!eg_mat[x][y].valid)
			return NAN;
		if (!eg_mat[x][y].valid_e && (mode==5|| mode == 6||mode == 7))
			return NAN;
		else
		{
			switch (mode)
			{
			case 0:
				return eg_mat[x][y].Cur_pixel.y - eg_mat[x][y].Displace_pixel.y;
				break;
			case 1:
				return eg_mat[x][y].Cur_pixel.x - eg_mat[x][y].Displace_pixel.x;
				break;
			case 2:
				return eg_mat[x][y].Displace_pixel.y;
				break;
			case 3:
				return eg_mat[x][y].Displace_pixel.x;
				break;
			case 4:
				return sqrt(eg_mat[x][y].Displace_pixel.y * eg_mat[x][y].Displace_pixel.y + eg_mat[x][y].Displace_pixel.x * eg_mat[x][y].Displace_pixel.x);
				break;
			case 5:
				if (eg_mat[x][y].error_e < th)
				{
					return eg_mat[x][y].Eyy;
				}
				else
				{
					return NAN;
				}
				break;
			case 6:
				if (eg_mat[x][y].error_e < th)
				{
					return eg_mat[x][y].Exx;
				}
				else
				{
					return NAN;
				}
				break;
			case 7:
				if (eg_mat[x][y].error_e < th)
				{
					return eg_mat[x][y].Exy;
				}
				else
				{
					return NAN;
				}
				break;
			case 8:
				return eg_mat[x][y].NCC;
				break;
			case 9:
				return eg_mat[x][y].iter;
				break;
			default:
				return NAN;
				break;
			}
		}

	}
	Image2D_Result_double::Image2D_Result_double(const Image2D_Result_double& other)
	{
		// 深拷贝 eg_mat
		if (other.eg_mat != nullptr)
		{
			width = other.width;
			height = other.height;

			eg_mat = (DIC_Result_2D_struct_double**)malloc(height * sizeof(DIC_Result_2D_struct_double*));
			DIC_Result_2D_struct_double* ptr1d = (DIC_Result_2D_struct_double*)calloc(width * height, sizeof(DIC_Result_2D_struct_double));
			memcpy(ptr1d, other.eg_mat[0], width * height * sizeof(DIC_Result_2D_struct_double));

			for (int i = 0; i < height; i++)
			{
				eg_mat[i] = ptr1d + i * width;
			}

			before_mat = (DIC_Result_before_function_struct_double**)malloc(height * sizeof(DIC_Result_before_function_struct_double*));
			DIC_Result_before_function_struct_double* ptr1dbf = (DIC_Result_before_function_struct_double*)calloc(width * height, sizeof(DIC_Result_before_function_struct_double));
			memcpy(ptr1dbf, other.before_mat[0], width * height * sizeof(DIC_Result_before_function_struct_double));

			for (int i = 0; i < height; i++)
			{
				before_mat[i] = ptr1dbf + i * width;
			}
		}
		else
		{
			eg_mat = nullptr;
			before_mat = nullptr;
			width = height = 0;
		}
	}
	Image2D_Result_double& Image2D_Result_double::operator=(const Image2D_Result_double& other)
	{
		if (this == &other)
			return *this;

		// 释放旧的资源
		Delete2D_Result();

		// 深拷贝 eg_mat 和 before_mat
		if (other.eg_mat != nullptr)
		{
			width = other.width;
			height = other.height;

			eg_mat = (DIC_Result_2D_struct_double**)malloc(height * sizeof(DIC_Result_2D_struct_double*));
			DIC_Result_2D_struct_double* ptr1d = (DIC_Result_2D_struct_double*)calloc(width * height, sizeof(DIC_Result_2D_struct_double));
			memcpy(ptr1d, other.eg_mat[0], width * height * sizeof(DIC_Result_2D_struct_double));

			for (int i = 0; i < height; i++)
			{
				eg_mat[i] = ptr1d + i * width;
			}

			before_mat = (DIC_Result_before_function_struct_double**)malloc(height * sizeof(DIC_Result_before_function_struct_double*));

			DIC_Result_before_function_struct_double* ptr1dbf = (DIC_Result_before_function_struct_double*)calloc(width * height, sizeof(DIC_Result_before_function_struct_double));
			memcpy(ptr1dbf, other.before_mat[0], width * height * sizeof(DIC_Result_before_function_struct_double));

			for (int i = 0; i < height; i++)
			{
				before_mat[i] = ptr1dbf + i * width;
			}
		}
		else
		{
			eg_mat = nullptr;
			before_mat = nullptr;
			width = height = 0;
		}

		return *this;
	}
	void Image2D_Result_double::Delete2D_Result()
	{
		if (eg_mat != nullptr)
		{
			free(eg_mat[0]);
			free(eg_mat);
			eg_mat = nullptr;
		}

		if (before_mat != nullptr)
		{
			free(before_mat[0]);
			free(before_mat);
			before_mat = nullptr;
		}
	}
	Image2D_Result_double::~Image2D_Result_double()
	{
		Delete2D_Result();
	}

	//Result3D mat
	Image3D_Result_double::Image3D_Result_double()
	{
		eg_mat = nullptr;
		before_mat = nullptr;
	}
	Image3D_Result_double::Image3D_Result_double(int width, int height)
	{
		eg_mat = nullptr;
		DIC_Result_3D_struct_double a;
		DIC_Result_3D_struct_double* ptr1d = (DIC_Result_3D_struct_double*)calloc(width * height
			, sizeof(DIC_Result_3D_struct_double));
		eg_mat = (DIC_Result_3D_struct_double**)malloc(height * sizeof(DIC_Result_3D_struct_double*));

		for (int i = 0; i < height; i++)
		{
			eg_mat[i] = ptr1d + i * width;
		}

		before_mat = nullptr;
		DIC_Result_before_function_struct_3D_double* ptr1dbf = (DIC_Result_before_function_struct_3D_double*)calloc(width * height
			, sizeof(Hess_struct_double));
		before_mat = (DIC_Result_before_function_struct_3D_double**)malloc(height * sizeof(DIC_Result_before_function_struct_3D_double*));

		for (int i = 0; i < height; i++)
		{
			before_mat[i] = ptr1dbf + i * width;
		}


		this->width = width;
		this->height = height;
	}
	void Image3D_Result_double::set(int width, int height)
	{
		eg_mat = nullptr;
		DIC_Result_3D_struct_double* ptr1d = (DIC_Result_3D_struct_double*)calloc(width * height
			, sizeof(DIC_Result_3D_struct_double));
		eg_mat = (DIC_Result_3D_struct_double**)malloc(height * sizeof(DIC_Result_3D_struct_double*));

		for (int i = 0; i < height; i++)
		{
			eg_mat[i] = ptr1d + i * width;
		}

		before_mat = nullptr;
		DIC_Result_before_function_struct_3D_double* ptr1dbf = (DIC_Result_before_function_struct_3D_double*)calloc(width * height
			, sizeof(DIC_Result_before_function_struct_3D_double));
		before_mat = (DIC_Result_before_function_struct_3D_double**)malloc(height * sizeof(DIC_Result_before_function_struct_3D_double*));

		for (int i = 0; i < height; i++)
		{
			before_mat[i] = ptr1dbf + i * width;
		}


		this->width = width;
		this->height = height;
	}
	double Image3D_Result_double::check_valid(int x, int y, int mode, double th)
	{
		/*if (eg_mat == nullptr)
			return NAN;
		if (x >= height || x < 0 || y >= width || y < 0)
			return NAN;
		if (!eg_mat[x][y].valid)
			return NAN;
		if (!eg_mat[x][y].valid_e && (mode == 5 || mode == 6 || mode == 7))
			return NAN;
		else
		{
			switch (mode)
			{
			case 0:
				return eg_mat[x][y].Cur_pixel.y - eg_mat[x][y].Displace_pixel.y;
				break;
			case 1:
				return eg_mat[x][y].Cur_pixel.x - eg_mat[x][y].Displace_pixel.x;
				break;
			case 2:
				return eg_mat[x][y].Displace_pixel.y;
				break;
			case 3:
				return eg_mat[x][y].Displace_pixel.x;
				break;
			case 4:
				return sqrt(eg_mat[x][y].Displace_pixel.y * eg_mat[x][y].Displace_pixel.y + eg_mat[x][y].Displace_pixel.x * eg_mat[x][y].Displace_pixel.x);
				break;
			case 5:
				if (eg_mat[x][y].error_e < th)
				{
					return eg_mat[x][y].Eyy;
				}
				else
				{
					return NAN;
				}
				break;
			case 6:
				if (eg_mat[x][y].error_e < th)
				{
					return eg_mat[x][y].Exx;
				}
				else
				{
					return NAN;
				}
				break;
			case 7:
				if (eg_mat[x][y].error_e < th)
				{
					return eg_mat[x][y].Exy;
				}
				else
				{
					return NAN;
				}
				break;
			case 8:
				return eg_mat[x][y].NCC;
				break;
			case 9:
				return eg_mat[x][y].iter;
				break;
			default:
				return NAN;
				break;
			}
		}*/

		return NAN;
	}
	Image3D_Result_double::Image3D_Result_double(const Image3D_Result_double& other)
	{
		// 深拷贝 eg_mat
		if (other.eg_mat != nullptr)
		{
			width = other.width;
			height = other.height;

			eg_mat = (DIC_Result_3D_struct_double**)malloc(height * sizeof(DIC_Result_3D_struct_double*));
			DIC_Result_3D_struct_double* ptr1d = (DIC_Result_3D_struct_double*)calloc(width * height, sizeof(DIC_Result_3D_struct_double));
			memcpy(ptr1d, other.eg_mat[0], width * height * sizeof(DIC_Result_3D_struct_double));

			for (int i = 0; i < height; i++)
			{
				eg_mat[i] = ptr1d + i * width;
			}

			before_mat = (DIC_Result_before_function_struct_3D_double**)malloc(height * sizeof(DIC_Result_before_function_struct_3D_double*));
			DIC_Result_before_function_struct_3D_double* ptr1dbf = (DIC_Result_before_function_struct_3D_double*)calloc(width * height, sizeof(DIC_Result_before_function_struct_3D_double));
			memcpy(ptr1dbf, other.before_mat[0], width * height * sizeof(DIC_Result_before_function_struct_3D_double));

			for (int i = 0; i < height; i++)
			{
				before_mat[i] = ptr1dbf + i * width;
			}
		}
		else
		{
			eg_mat = nullptr;
			before_mat = nullptr;
			width = height = 0;
		}
	}
	Image3D_Result_double& Image3D_Result_double::operator=(const Image3D_Result_double& other)
	{
		if (this == &other)
			return *this;

		// 释放旧的资源
		Delete3D_Result();

		// 深拷贝 eg_mat 和 before_mat
		if (other.eg_mat != nullptr)
		{
			width = other.width;
			height = other.height;

			eg_mat = (DIC_Result_3D_struct_double**)malloc(height * sizeof(DIC_Result_3D_struct_double*));
			DIC_Result_3D_struct_double* ptr1d = (DIC_Result_3D_struct_double*)calloc(width * height, sizeof(DIC_Result_3D_struct_double));
			memcpy(ptr1d, other.eg_mat[0], width * height * sizeof(DIC_Result_3D_struct_double));

			for (int i = 0; i < height; i++)
			{
				eg_mat[i] = ptr1d + i * width;
			}

			before_mat = (DIC_Result_before_function_struct_3D_double**)malloc(height * sizeof(DIC_Result_before_function_struct_3D_double*));

			DIC_Result_before_function_struct_3D_double* ptr1dbf = (DIC_Result_before_function_struct_3D_double*)calloc(width * height, sizeof(DIC_Result_before_function_struct_3D_double));
			memcpy(ptr1dbf, other.before_mat[0], width * height * sizeof(DIC_Result_before_function_struct_3D_double));

			for (int i = 0; i < height; i++)
			{
				before_mat[i] = ptr1dbf + i * width;
			}
		}
		else
		{
			eg_mat = nullptr;
			before_mat = nullptr;
			width = height = 0;
		}

		return *this;
	}
	void Image3D_Result_double::Delete3D_Result()
	{
		if (eg_mat != nullptr)
		{
			free(eg_mat[0]);
			free(eg_mat);
			eg_mat = nullptr;
		}

		if (before_mat != nullptr)
		{
			free(before_mat[0]);
			free(before_mat);
			before_mat = nullptr;
		}
	}
	Image3D_Result_double::~Image3D_Result_double()
	{
		Delete3D_Result();
	}


	//Mean mat
	Image2D_Mean_double::Image2D_Mean_double()
	{
		eg_mat = nullptr;
	}
	Image2D_Mean_double::Image2D_Mean_double(const Image2D_Mean_double& other)
	{
		if (other.eg_mat != nullptr)
		{
			width = other.width;
			height = other.height;

			// 分配并复制 eg_mat
			eg_mat = (Mean_struct_double**)malloc(height * sizeof(Mean_struct_double*));
			Mean_struct_double* ptr1d = (Mean_struct_double*)calloc(width * height, sizeof(Mean_struct_double));
			memcpy(ptr1d, other.eg_mat[0], width * height * sizeof(Mean_struct_double));

			for (int i = 0; i < height; ++i)
			{
				eg_mat[i] = ptr1d + i * width;
			}
		}
		else
		{
			eg_mat = nullptr;
			width = height = 0;
		}
	}
	Image2D_Mean_double::Image2D_Mean_double(int width, int height)
	{
		eg_mat = nullptr;
		Mean_struct_double* ptr1d = (Mean_struct_double*)calloc(width * height
			, sizeof(Mean_struct_double));
		eg_mat = (Mean_struct_double**)malloc(height * sizeof(Mean_struct_double*));

		for (int i = 0; i < height; i++)
		{
			eg_mat[i] = ptr1d + i * width;
		}

		this->width = width;
		this->height = height;
	}
	Image2D_Mean_double& Image2D_Mean_double::operator=(const Image2D_Mean_double& other)
	{
		if (this == &other)
			return *this;

		// 释放当前的内存
		Delete2D_Mean();

		if (other.eg_mat != nullptr)
		{
			width = other.width;
			height = other.height;

			// 分配并复制 eg_mat
			eg_mat = (Mean_struct_double**)malloc(height * sizeof(Mean_struct_double*));
			Mean_struct_double* ptr1d = (Mean_struct_double*)calloc(width * height, sizeof(Mean_struct_double));
			memcpy(ptr1d, other.eg_mat[0], width * height * sizeof(Mean_struct_double));

			for (int i = 0; i < height; ++i)
			{
				eg_mat[i] = ptr1d + i * width;
			}
		}
		else
		{
			eg_mat = nullptr;
			width = height = 0;
		}

		return *this;
	}
	void Image2D_Mean_double::Delete2D_Mean()
	{
		if (eg_mat == nullptr)
			return;
		free(eg_mat[0]);
		free(eg_mat);
		eg_mat = nullptr;
	}
	Image2D_Mean_double::~Image2D_Mean_double()
	{
		Delete2D_Mean();
	}

	//Hess mat
	Image2D_Hess_double::Image2D_Hess_double()
	{
		eg_mat = nullptr;
		eg_mat2 = nullptr;
	}
	Image2D_Hess_double::Image2D_Hess_double(int width, int height, int step, DIC_order Or)
	{
		width_in = (int)((width - 1) / step) + 1;
		height_in = (int)((height - 1) / step) + 1;
		this->step = step;
		switch (Or)
		{
		case First_order:
		{
			eg_mat = nullptr;
			Hess_struct_double* ptr1d = (Hess_struct_double*)calloc(width_in * height_in
				, sizeof(Hess_struct_double));
			eg_mat = (Hess_struct_double**)malloc(height_in * sizeof(Hess_struct_double*));

			for (int i = 0; i < height_in; i++)
			{
				eg_mat[i] = ptr1d + i * width_in;
			}
		}
		break;
		case Second_order:
		{
			eg_mat2 = nullptr;
			Hess_struct2_double* ptr1d2 = (Hess_struct2_double*)calloc(width_in * height_in
				, sizeof(Hess_struct2_double));
			eg_mat2 = (Hess_struct2_double**)malloc(height_in * sizeof(Hess_struct2_double*));

			for (int i = 0; i < height_in; i++)
			{
				eg_mat2[i] = ptr1d2 + i * width_in;
			}
		}
		break;
		case D32_mixed:
		{
			eg_mat = nullptr;
			Hess_struct_double* ptr1d = (Hess_struct_double*)calloc(width_in * height_in
				, sizeof(Hess_struct_double));
			eg_mat = (Hess_struct_double**)malloc(height_in * sizeof(Hess_struct_double*));

			for (int i = 0; i < height_in; i++)
			{
				eg_mat[i] = ptr1d + i * width_in;
			}

			eg_mat2 = nullptr;
			Hess_struct2_double* ptr1d2 = (Hess_struct2_double*)calloc(width_in * height_in
				, sizeof(Hess_struct2_double));
			eg_mat2 = (Hess_struct2_double**)malloc(height_in * sizeof(Hess_struct2_double*));

			for (int i = 0; i < height_in; i++)
			{
				eg_mat2[i] = ptr1d2 + i * width_in;
			}
		}
		break;
		default:
		{
			eg_mat = nullptr;
			Hess_struct_double* ptr1d = (Hess_struct_double*)calloc(width_in * height_in
				, sizeof(Hess_struct_double));
			eg_mat = (Hess_struct_double**)malloc(height_in * sizeof(Hess_struct_double*));

			for (int i = 0; i < height_in; i++)
			{
				eg_mat[i] = ptr1d + i * width_in;
			}
		}
		break;
		}



		this->width = width;
		this->height = height;
	}
	Hess_struct_double& Image2D_Hess_double::at_hess(int pp, int qq)
	{
		return eg_mat[pp / step][qq / step];
	}
	Hess_struct2_double& Image2D_Hess_double::at_hess2(int pp, int qq)
	{
		return eg_mat2[pp / step][qq / step];
	}
	Hess_struct_double* Image2D_Hess_double::get_hess_ptr()const
	{
		if (eg_mat != nullptr)
		{
			return eg_mat[0];
		}
		else
		{
			return nullptr;
		}
	}
	Hess_struct2_double* Image2D_Hess_double::get_hess2_ptr()const
	{
		if (eg_mat2 != nullptr)
		{
			return eg_mat2[0];
		}
		else
		{
			return nullptr;
		}
	}
	Image2D_Hess_double::Image2D_Hess_double(const Image2D_Hess_double& other)
	{
		if (other.get_hess_ptr() != nullptr)
		{
			width = other.width;
			height = other.height;
			width_in = other.width_in;
			height_in = other.height_in;
			step = other.step;

			// 分配并复制 eg_mat
			eg_mat = (Hess_struct_double**)malloc(height_in * sizeof(Hess_struct_double*));
			Hess_struct_double* ptr1d = (Hess_struct_double*)calloc(width_in * height_in, sizeof(Hess_struct_double));
			memcpy(ptr1d, other.get_hess_ptr(), width_in * height_in * sizeof(Hess_struct_double));

			for (int i = 0; i < height_in; ++i)
			{
				eg_mat[i] = ptr1d + i * width_in;
			}
		}
		else
		{
			eg_mat = nullptr;
		}
		if (other.get_hess2_ptr() != nullptr)
		{
			width = other.width;
			height = other.height;
			width_in = other.width_in;
			height_in = other.height_in;
			step = other.step;

			eg_mat2 = (Hess_struct2_double**)malloc(height_in * sizeof(Hess_struct2_double*));
			Hess_struct2_double* ptr1d2 = (Hess_struct2_double*)calloc(width_in * height_in, sizeof(Hess_struct2_double));
			memcpy(ptr1d2, other.get_hess2_ptr(), width * height_in * sizeof(Hess_struct2_double));

			for (int i = 0; i < height_in; ++i)
			{
				eg_mat2[i] = ptr1d2 + i * width_in;
			}
		}
		else
		{
			eg_mat2 = nullptr;
		}

	}
	Image2D_Hess_double& Image2D_Hess_double::operator=(const Image2D_Hess_double& other)
	{
		if (this == &other)  // 防止自赋值
			return *this;

		// 释放当前的 2D Hess
		Delete2D_Hess();

		if (other.get_hess_ptr() != nullptr)
		{
			width = other.width;
			height = other.height;
			width_in = other.width_in;
			height_in = other.height_in;
			step = other.step;

			// 分配并复制 eg_mat
			eg_mat = (Hess_struct_double**)malloc(height_in * sizeof(Hess_struct_double*));
			Hess_struct_double* ptr1d = (Hess_struct_double*)calloc(width_in * height_in, sizeof(Hess_struct_double));
			memcpy(ptr1d, other.get_hess_ptr(), width_in * height_in * sizeof(Hess_struct_double));

			for (int i = 0; i < height_in; ++i)
			{
				eg_mat[i] = ptr1d + i * width_in;
			}
		}
		else
		{
			eg_mat = nullptr;
		}

		if(other.get_hess2_ptr() != nullptr)
		{
			width = other.width;
			height = other.height;
			width_in = other.width_in;
			height_in = other.height_in;
			step = other.step;
			// 分配并复制 eg_mat2
			eg_mat2 = (Hess_struct2_double**)malloc(height_in * sizeof(Hess_struct2_double*));
			Hess_struct2_double* ptr1d2 = (Hess_struct2_double*)calloc(width_in * height_in, sizeof(Hess_struct2_double));
			memcpy(ptr1d2, other.get_hess2_ptr(), width_in * height_in * sizeof(Hess_struct2_double));

			for (int i = 0; i < height_in; ++i)
			{
				eg_mat2[i] = ptr1d2 + i * width_in;
			}
		}
		else
		{
			eg_mat2 = nullptr;
		}


		return *this;
	}
	void Image2D_Hess_double::Delete2D_Hess()
	{
		if (eg_mat != nullptr)
		{
			free(eg_mat[0]);
			free(eg_mat);
			eg_mat = nullptr;
		}
		if (eg_mat2 != nullptr)
		{
			free(eg_mat2[0]);
			free(eg_mat2);
			eg_mat2 = nullptr;
		}
	}
	Image2D_Hess_double::~Image2D_Hess_double()
	{
		Delete2D_Hess();
	}

	//InterpCoef mat
	Image2D_InterpCoef_double::Image2D_InterpCoef_double()
	{
		eg_mat = nullptr;
	}
	Image2D_InterpCoef_double::Image2D_InterpCoef_double(int width, int height)
	{
		eg_mat = nullptr;
		InterpCoef_struct_double* ptr1d = (InterpCoef_struct_double*)calloc(width * height
			, sizeof(InterpCoef_struct_double));
		eg_mat = (InterpCoef_struct_double**)malloc(height * sizeof(InterpCoef_struct_double*));

		for (int i = 0; i < height; i++)
		{
			eg_mat[i] = ptr1d + i * width;
		}

		this->width = width;
		this->height = height;
	}
	Image2D_InterpCoef_double::Image2D_InterpCoef_double(const Image2D_InterpCoef_double& other)
	{
		if (other.eg_mat != nullptr)
		{
			width = other.width;
			height = other.height;

			// 分配并复制 eg_mat
			eg_mat = (InterpCoef_struct_double**)malloc(height * sizeof(InterpCoef_struct_double*));
			InterpCoef_struct_double* ptr1d = (InterpCoef_struct_double*)calloc(width * height, sizeof(InterpCoef_struct_double));
			memcpy(ptr1d, other.eg_mat[0], width * height * sizeof(InterpCoef_struct_double));

			for (int i = 0; i < height; ++i)
			{
				eg_mat[i] = ptr1d + i * width;
			}
		}
		else
		{
			eg_mat = nullptr;
			width = height = 0;
		}
	}
	Image2D_InterpCoef_double& Image2D_InterpCoef_double::operator=(const Image2D_InterpCoef_double& other)
	{
		if (this == &other)  // 防止自赋值
			return *this;

		// 释放当前的内存
		Delete2D_InterpCoef();

		if (other.eg_mat != nullptr)
		{
			width = other.width;
			height = other.height;

			// 分配并复制 eg_mat
			eg_mat = (InterpCoef_struct_double**)malloc(height * sizeof(InterpCoef_struct_double*));
			InterpCoef_struct_double* ptr1d = (InterpCoef_struct_double*)calloc(width * height, sizeof(InterpCoef_struct_double));
			memcpy(ptr1d, other.eg_mat[0], width * height * sizeof(InterpCoef_struct_double));

			for (int i = 0; i < height; ++i)
			{
				eg_mat[i] = ptr1d + i * width;
			}
		}
		else
		{
			eg_mat = nullptr;
			width = height = 0;
		}

		return *this;
	}
	void Image2D_InterpCoef_double::Delete2D_InterpCoef()
	{
		if (eg_mat == nullptr)
			return;
		free(eg_mat[0]);
		free(eg_mat);
		eg_mat = nullptr;
	}
	Image2D_InterpCoef_double::~Image2D_InterpCoef_double()
	{
		Delete2D_InterpCoef();
	}


	//2D Mask
	Image2D_Mask_double::Image2D_Mask_double()
	{
	}
	Image2D_Mask_double::Image2D_Mask_double(int width, int height)
	{
		eg_mat = Eigen::MatrixXd::Ones(height, width);
		this->width = width;
		this->height = height;
		roi_mat = cv::Rect(0, 0,
			width, height);
	}
	Image2D_Mask_double::Image2D_Mask_double(int width, int height, int point_x_begin, int point_x_end
		, int point_y_begin, int point_y_end)
	{
		eg_mat = Eigen::MatrixXd::Zero(height, width);
		point_x_begin = point_x_begin < 0 ? 0 : point_x_begin;
		point_y_begin = point_y_begin < 0 ? 0 : point_y_begin;
		point_x_end = point_x_end > width ? width : point_x_end;
		point_y_end = point_y_end > width ? width : point_y_end;
		for (int ii = point_x_begin; ii < point_x_end; ++ii)
		{
			for (int jj = point_y_begin; jj < point_y_end; ++jj)
			{
				eg_mat(ii, jj) = 1;
				eg_mat(ii, jj) = 1;
				eg_mat(ii, jj) = 1;
			}
		}
		this->width = width;
		this->height = height;
		roi_mat = cv::Rect(point_x_begin, point_y_begin,
			point_x_end - point_x_begin, point_y_end - point_y_begin);
	}

	Image2D_Mask_double::Image2D_Mask_double(std::string file_path, int gray_value, bool valid_mode)
	{
		auto cv_mat = cv::imread(file_path, cv::IMREAD_GRAYSCALE);

		if (!cv_mat.data)
		{
			throw std::string("Fail to load file: " + file_path);
		}
		if (valid_mode)
		{
			cv::threshold(cv_mat, cv_mat, gray_value, 255, cv::THRESH_BINARY);
		}
		else
		{
			cv::threshold(cv_mat, cv_mat, gray_value, 255, cv::THRESH_BINARY_INV);
		}
		width = cv_mat.cols;
		height = cv_mat.rows;
		eg_mat.resize(height, width);
		cv::cv2eigen(cv_mat, eg_mat);

		int point_x_begin = cv_mat.cols;
		int point_x_end = cv_mat.rows;
		int point_y_begin = 0;
		int point_y_end = 0;
		for (int ii = 0; ii < cv_mat.cols; ++ii)
		{
			for (int jj = 0; jj < cv_mat.rows; ++jj)
			{
				if (eg_mat(ii, jj) != 0)
				{
					point_x_begin = ii < point_x_begin ? ii : point_x_begin;
					point_y_begin = jj < point_y_begin ? jj : point_y_begin;
					point_x_end = ii > point_x_end ? ii : point_x_end;
					point_y_end = jj > point_y_end ? jj : point_y_end;
				}
			}
		}
		roi_mat = cv::Rect(point_x_begin, point_y_begin,
			point_x_end - point_x_begin + 1, point_y_end - point_y_begin + 1);
	}

	Image2D_Mask_double::Image2D_Mask_double(cv::Mat image_mat, int gray_value, bool valid_mode)
	{
		if (!image_mat.data)
		{
			throw std::string("Mat data error");
		}
		if (image_mat.channels() == 3)
		{
			cv::cvtColor(image_mat, image_mat, cv::COLOR_BGR2GRAY);
		}
		auto cv_mat = image_mat;
		width = cv_mat.cols;
		height = cv_mat.rows;
		eg_mat.resize(height, width);

		cv::cv2eigen(cv_mat, eg_mat);


		int point_x_begin = cv_mat.cols;
		int point_x_end = cv_mat.rows;
		int point_y_begin = 0;
		int point_y_end = 0;
		for (int ii = 0; ii < cv_mat.cols; ++ii)
		{
			for (int jj = 0; jj < cv_mat.rows; ++jj)
			{
				if (eg_mat(ii, jj) != 0)
				{
					point_x_begin = ii < point_x_begin ? ii : point_x_begin;
					point_y_begin = jj < point_y_begin ? jj : point_y_begin;
					point_x_end = ii > point_x_end ? ii : point_x_end;
					point_y_end = jj > point_y_end ? jj : point_y_end;
				}
			}
		}
		roi_mat = cv::Rect(point_x_begin, point_y_begin,
			point_x_end - point_x_begin + 1, point_y_end - point_y_begin + 1);
	}
	void Image2D_Mask_double::load(std::string file_path)
	{
		auto cv_mat = cv::imread(file_path, cv::IMREAD_GRAYSCALE);

		if (!cv_mat.data)
		{
			throw std::string("Fail to load file: " + file_path);
		}


		if (width != cv_mat.cols || height != cv_mat.rows)
		{
			width = cv_mat.cols;
			height = cv_mat.rows;
			eg_mat.resize(height, width);
		}

		cv::cv2eigen(cv_mat, eg_mat);
	}

	//2D image
	Image2D_double::Image2D_double(int width, int height, DIC_Params Dp)
	{
		eg_mat = Eigen::MatrixXd::Zero(height, width);
		this->width = width;
		this->height = height;
		mask_mat = Image2D_Mask_double(width, height);
		DIC_P = Dp;
		load_valid_image = false;
	}

	void Image2D_double::set(int width, int height)
	{
		eg_mat = Eigen::MatrixXd::Zero(height, width);
		this->width = width;
		this->height = height;
		mask_mat = Image2D_Mask_double(width, height);
	}
	Image2D_double::Image2D_double(std::string file_path, DIC_Params Dp)
	{
		cv_mat = cv::imread(file_path, cv::IMREAD_GRAYSCALE);

		if (!cv_mat.data)
		{
			load_valid_image = false;
			throw std::string("Fail to load file: " + file_path);
			return;
		}

		this->file_path = file_path;
		width = cv_mat.cols;
		height = cv_mat.rows;
		eg_mat.resize(height, width);

		cv::cv2eigen(cv_mat, eg_mat);
		mask_mat = Image2D_Mask_double(width, height);
		DIC_P = Dp;
		load_valid_image = true;
	}

	Image2D_double::Image2D_double(cv::Mat image_mat, DIC_Params Dp)
	{
		if (!image_mat.data)
		{
			load_valid_image = false;
			throw std::string("Mat data error");
			return;
		}
		if (image_mat.channels() == 3)
		{
			cv::cvtColor(image_mat, image_mat, cv::COLOR_BGR2GRAY);
		}
		cv_mat = image_mat;
		this->file_path = "USER";
		width = cv_mat.cols;
		height = cv_mat.rows;
		eg_mat.resize(height, width);

		cv::cv2eigen(cv_mat, eg_mat);
		mask_mat = Image2D_Mask_double(width, height);
		DIC_P = Dp;
		load_valid_image = true;
	}

	Image2D_double::~Image2D_double()
	{
		//if (interpcoef_mat.eg_mat != nullptr)
		//{
		//	interpcoef_mat.Delete2D_InterpCoef();
		//}
		//if (hess_mat.eg_mat != nullptr)
		//{
		//	hess_mat.Delete2D_Hess();
		//}
		//if (mean_mat.eg_mat != nullptr)
		//{
		//	mean_mat.Delete2D_Mean();
		//}
	}
	void Image2D_double::load(std::string file_path)
	{
		cv_mat = cv::imread(file_path, cv::IMREAD_GRAYSCALE);

		if (!cv_mat.data)
		{
			load_valid_image = false;
			return;
		}

		this->file_path = file_path;

		if (width != cv_mat.cols || height != cv_mat.rows)
		{
			width = cv_mat.cols;
			height = cv_mat.rows;
			eg_mat.resize(height, width);
		}

		cv::cv2eigen(cv_mat, eg_mat);
		mask_mat = Image2D_Mask_double(width, height);
		load_valid_image = true;
	}
	void Image2D_double::SetDICparam(DIC_Params dp)
	{
		DIC_P = dp;
	}

	DIC_Params Image2D_double::GetDICparam()
	{
		return DIC_P;
	}
	void Image2D_double::SetMask(Image2D_Mask_double mask)
	{
		mask_mat = mask;
	}



	bool Image2D_double::perform_mean_value()
	{
		if (!load_valid_image)
		{
			return false;
		}
		if (mean_mat.eg_mat != nullptr)
		{
			mean_mat.Delete2D_Mean();
		}
		mean_mat = Image2D_Mean_double(width, height);
		if (!DIC_P.used_gpu)
		{
			get_statistic(&eg_mat, DIC_P.radius, &mean_mat, DIC_P.area_type);
		}
		else
		{
			get_statistic_gpu(&eg_mat, DIC_P.radius, &mean_mat, DIC_P.area_type);
		}
		return true;
	}

	bool Image2D_double::perform_interpcoef()
	{
		if (!load_valid_image)
		{
			return false;
		}
		if (interpcoef_mat.eg_mat != nullptr)
		{
			interpcoef_mat.Delete2D_InterpCoef();
		}
		interpcoef_mat = Image2D_InterpCoef_double(width, height);
		if (!DIC_P.used_gpu)
		{
			get_bicvar(&eg_mat, DIC_P.interpolation_base, &interpcoef_mat);
		}
		else
		{
			get_bicvar_gpu(&eg_mat, DIC_P.interpolation_base, &interpcoef_mat);
		}
		return true;
	}

	bool Image2D_double::perform_hess()
	{
		if (!load_valid_image)
		{
			return false;
		}
		if (hess_mat.get_hess_ptr() != nullptr || hess_mat.get_hess2_ptr() != nullptr)
		{
			hess_mat.Delete2D_Hess();
		}
		if (interpcoef_mat.eg_mat == nullptr)
		{
			if (!DIC_P.used_gpu)
			{
				if (!perform_interpcoef())
				{
					return false;
				}
				hess_mat = Image2D_Hess_double(width, height, DIC_P.interval, DIC_P.order);
				switch (DIC_P.order)
				{
				case First_order:
					get_hess(&eg_mat, &interpcoef_mat, &mask_mat, DIC_P.radius, DIC_P.interval, DIC_P.area_type, DIC_P.interpolation_base, &hess_mat);
					break;
				case Second_order:
					get_hess2(&eg_mat, &interpcoef_mat, &mask_mat, DIC_P.radius, DIC_P.interval, DIC_P.area_type, DIC_P.interpolation_base, &hess_mat);
					break;
				case D32_mixed:
					get_hess(&eg_mat, &interpcoef_mat, &mask_mat, DIC_P.radius, DIC_P.interval, DIC_P.area_type, DIC_P.interpolation_base, &hess_mat);
					get_hess2(&eg_mat, &interpcoef_mat, &mask_mat, DIC_P.radius, DIC_P.interval, DIC_P.area_type, DIC_P.interpolation_base, &hess_mat);
					break;
				default:
					get_hess(&eg_mat, &interpcoef_mat, &mask_mat, DIC_P.radius, DIC_P.interval, DIC_P.area_type, DIC_P.interpolation_base, &hess_mat);
					break;
				}
			}
			else
			{
				if (interpcoef_mat.eg_mat != nullptr)
				{
					interpcoef_mat.Delete2D_InterpCoef();
				}
				interpcoef_mat = Image2D_InterpCoef_double(width, height);
				hess_mat = Image2D_Hess_double(width, height, DIC_P.interval, DIC_P.order);
				get_hess_and_bicvar_gpu(&eg_mat, &mask_mat, DIC_P.radius, DIC_P.interval, DIC_P.area_type, DIC_P.interpolation_base, &hess_mat, &interpcoef_mat);
			}
		}
		else
		{
			hess_mat = Image2D_Hess_double(width, height, DIC_P.interval, DIC_P.order);
			if (!DIC_P.used_gpu)
			{
				switch (DIC_P.order)
				{
				case First_order:
					get_hess(&eg_mat, &interpcoef_mat, &mask_mat, DIC_P.radius, DIC_P.interval, DIC_P.area_type, DIC_P.interpolation_base, &hess_mat);
					break;
				case Second_order:
					get_hess2(&eg_mat, &interpcoef_mat, &mask_mat, DIC_P.radius, DIC_P.interval, DIC_P.area_type, DIC_P.interpolation_base, &hess_mat);
					break;
				case D32_mixed:
					get_hess(&eg_mat, &interpcoef_mat, &mask_mat, DIC_P.radius, DIC_P.interval, DIC_P.area_type, DIC_P.interpolation_base, &hess_mat);
					get_hess2(&eg_mat, &interpcoef_mat, &mask_mat, DIC_P.radius, DIC_P.interval, DIC_P.area_type, DIC_P.interpolation_base, &hess_mat);
					break;
				default:
					get_hess(&eg_mat, &interpcoef_mat, &mask_mat, DIC_P.radius, DIC_P.interval, DIC_P.area_type, DIC_P.interpolation_base, &hess_mat);
					break;
				}
			}
			else
			{
				get_hess_gpu(&eg_mat, &interpcoef_mat, &mask_mat, DIC_P.radius, DIC_P.interval, &hess_mat);
			}
		}
		return true;
	}

	void Image2D_double::get_statistic(Eigen::MatrixXd* value_mat, int window_R, Image2D_Mean_double* sta_mat, Window_Cross_type cross)
	{
		for (int ii = 0; ii < value_mat->rows(); ++ii)
		{
			for (int jj = 0; jj < value_mat->cols(); ++jj)
			{
				sta_mat->eg_mat[ii][jj].valid = false;
			}
		}
		switch (cross)
		{
		case Circle_type:
		{

			double Num_weight = 0;
			int duak_R = window_R * window_R;
			Eigen::MatrixXd Cross_matrix = Eigen::MatrixXd::Zero(window_R * 2 + 1, window_R * 2 + 1);
			for (int pp = -window_R; pp < window_R + 1; ++pp)
			{
				for (int qq = -window_R; qq < window_R + 1; ++qq)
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
			}

			int rows = value_mat->rows();
			int cols = value_mat->cols();

#pragma omp parallel for //collapse(2)
			for (int ii = window_R; ii < (value_mat->rows() - window_R - 1); ++ii)
			{
				for (int jj = window_R; jj < (value_mat->cols() - window_R - 1); ++jj)
				{
					double mean_value = 0;
					for (int pp = ii - window_R; ii < ii +  1 + window_R; ++pp)
					{
						for (int qq = jj - window_R + 1; qq < jj + 1 + window_R; ++qq)
						{
							if (Cross_matrix(pp + window_R - ii, qq + window_R - jj))
							{
								mean_value += (*value_mat)(pp, qq);
							}
						}
					}
					sta_mat->eg_mat[ii][jj].mean_val = mean_value / Num_weight;
				}
			}
		}
			break;
		default:
		{

			double Num_weight = 0;
			int duak_R = window_R * window_R;
			double delta_x = 0, delta_y = 0;

			int rows = value_mat->rows();
			int cols = value_mat->cols();

			// 计算积分图
			Eigen::MatrixXd integral_image(rows + 1, cols + 1);
			integral_image.setZero();

			for (int i = 1; i <= rows; ++i)
			{
				for (int j = 1; j <= cols; ++j)
				{
					integral_image(i, j) = (*value_mat)(i - 1, j - 1) + integral_image(i - 1, j) + integral_image(i, j - 1) - integral_image(i - 1, j - 1);
				}
			}

			int window_size = 2 * window_R + 1;
			int window_area = window_size * window_size;

			// 使用积分图计算均值
			for (int ii = window_R; ii < (value_mat->rows() - window_R - 1); ++ii)
			{
				for (int jj = window_R; jj < (value_mat->cols() - window_R - 1); ++jj)
				{
					int x1 = ii - window_R;
					int x2 = ii + window_R;
					int y1 = jj - window_R;
					int y2 = jj + window_R;

					double sum = integral_image(x2 + 1, y2 + 1) - integral_image(x1, y2 + 1) - integral_image(x2 + 1, y1) + integral_image(x1, y1);

					sta_mat->eg_mat[ii][jj].mean_val = sum / window_area;
				}
			}
		}
			break;
		}
	}
	void Image2D_double::get_bicvar(Eigen::MatrixXd* value_mat, Interpolation_method interp, Image2D_InterpCoef_double* bicvar_mat)
	{
		switch (interp)
		{
		case Neareast_Interpolation:
		{
#pragma omp parallel for
			for (int pp = 1; pp < (value_mat->rows() - 1); pp++)
			{
				for (int qq = 1; qq < (value_mat->cols() - 1); qq++)
				{
					bicvar_mat->eg_mat[pp][qq].valid = true;
					bicvar_mat->eg_mat[pp][qq].InterpCoef_mat(1, 0) = 1.0 * (*value_mat)(pp + 1, qq) - 1.0 * (*value_mat)(pp, qq);
					bicvar_mat->eg_mat[pp][qq].InterpCoef_mat(0, 1) = 1.0 * (*value_mat)(pp, qq + 1) - 1.0 * (*value_mat)(pp, qq);
				}
			}
		}
		break;
		case Liner_Interpolation:
		{
#pragma omp parallel for
			for (int pp = 0; pp < (value_mat->rows() - 1); pp++)
			{
				for (int qq = 0; qq < (value_mat->cols() - 1); qq++)
				{
					bicvar_mat->eg_mat[pp][qq].valid = true;
					bicvar_mat->eg_mat[pp][qq].InterpCoef_mat(0, 0) = 1.0 * (*value_mat)(pp, qq);
					bicvar_mat->eg_mat[pp][qq].InterpCoef_mat(1, 0) = 1.0 * (*value_mat)(pp + 1, qq) - 1.0 * (*value_mat)(pp, qq);
					bicvar_mat->eg_mat[pp][qq].InterpCoef_mat(0, 1) = 1.0 * (*value_mat)(pp, qq + 1) - 1.0 * (*value_mat)(pp, qq);
					bicvar_mat->eg_mat[pp][qq].InterpCoef_mat(1, 1) = 1.0 * (*value_mat)(pp, qq) + 1.0 * (*value_mat)(pp + 1, qq + 1) - 1.0 * (*value_mat)(pp + 1, qq) - 1.0 * (*value_mat)(pp, qq + 1);
				}
			}
		}
		break;
		case Cubic_Interpolation:
		{
#pragma omp parallel for
			for (int pp = 0; pp < (value_mat->rows() - 3); pp++)
			{
				for (int qq = 0; qq < (value_mat->cols() - 3); qq++)
				{
					bicvar_mat->eg_mat[pp][qq].valid = true;
					bicvar_mat->eg_mat[pp + 1][qq + 1].InterpCoef_mat(0, 0) = 1.0 * (*value_mat)(pp + 1, qq + 1);
					bicvar_mat->eg_mat[pp + 1][qq + 1].InterpCoef_mat(1, 0) = 0.5 * (*value_mat)(pp + 2, qq + 1) - 0.5 * (*value_mat)(pp, qq + 1);
					bicvar_mat->eg_mat[pp + 1][qq + 1].InterpCoef_mat(2, 0) = 1.0 * (*value_mat)(pp, qq + 1) - 2.5 * (*value_mat)(pp + 1, qq + 1) + 2.0 * (*value_mat)(pp + 2, qq + 1) - 0.5 * (*value_mat)(pp + 3, qq + 1);
					bicvar_mat->eg_mat[pp + 1][qq + 1].InterpCoef_mat(3, 0) = 1.5 * (*value_mat)(pp + 1, qq + 1) - 0.5 * (*value_mat)(pp, qq + 1) - 1.5 * (*value_mat)(pp + 2, qq + 1) + 0.5 * (*value_mat)(pp + 3, qq + 1);
					bicvar_mat->eg_mat[pp + 1][qq + 1].InterpCoef_mat(0, 1) = 0.5 * (*value_mat)(pp + 1, qq + 2) - 0.5 * (*value_mat)(pp + 1, qq);
					bicvar_mat->eg_mat[pp + 1][qq + 1].InterpCoef_mat(1, 1) = 0.25 * (*value_mat)(pp, qq) - 0.25 * (*value_mat)(pp, qq + 2) - 0.25 * (*value_mat)(pp + 2, qq) + 0.25 * (*value_mat)(pp + 2, qq + 2);
					bicvar_mat->eg_mat[pp + 1][qq + 1].InterpCoef_mat(2, 1) = 0.5 * (*value_mat)(pp, qq + 2) - 0.5 * (*value_mat)(pp, qq) + 1.25 * (*value_mat)(pp + 1, qq) - 1.25 * (*value_mat)(pp + 1, qq + 2) - 1.0 * (*value_mat)(pp + 2, qq) + 1.0 * (*value_mat)(pp + 2, qq + 2) + 0.25 * (*value_mat)(pp + 3, qq) - 0.25 * (*value_mat)(pp + 3, qq + 2);
					bicvar_mat->eg_mat[pp + 1][qq + 1].InterpCoef_mat(3, 1) = 0.25 * (*value_mat)(pp, qq) - 0.25 * (*value_mat)(pp, qq + 2) - 0.75 * (*value_mat)(pp + 1, qq) + 0.75 * (*value_mat)(pp + 1, qq + 2) + 0.75 * (*value_mat)(pp + 2, qq) - 0.75 * (*value_mat)(pp + 2, qq + 2) - 0.25 * (*value_mat)(pp + 3, qq) + 0.25 * (*value_mat)(pp + 3, qq + 2);
					bicvar_mat->eg_mat[pp + 1][qq + 1].InterpCoef_mat(0, 2) = 1.0 * (*value_mat)(pp + 1, qq) - 2.5 * (*value_mat)(pp + 1, qq + 1) + 2.0 * (*value_mat)(pp + 1, qq + 2) - 0.5 * (*value_mat)(pp + 1, qq + 3);
					bicvar_mat->eg_mat[pp + 1][qq + 1].InterpCoef_mat(1, 2) = 1.25 * (*value_mat)(pp, qq + 1) - 0.5 * (*value_mat)(pp, qq) - 1.0 * (*value_mat)(pp, qq + 2) + 0.25 * (*value_mat)(pp, qq + 3) + 0.5 * (*value_mat)(pp + 2, qq) - 1.25 * (*value_mat)(pp + 2, qq + 1) + 1.0 * (*value_mat)(pp + 2, qq + 2) - 0.25 * (*value_mat)(pp + 2, qq + 3);
					bicvar_mat->eg_mat[pp + 1][qq + 1].InterpCoef_mat(2, 2) = 1.0 * (*value_mat)(pp, qq) - 2.5 * (*value_mat)(pp, qq + 1) + 2.0 * (*value_mat)(pp, qq + 2) - 0.5 * (*value_mat)(pp, qq + 3) - 2.5 * (*value_mat)(pp + 1, qq) + 6.25 * (*value_mat)(pp + 1, qq + 1) - 5.0 * (*value_mat)(pp + 1, qq + 2) + 1.25 * (*value_mat)(pp + 1, qq + 3) + 2.0 * (*value_mat)(pp + 2, qq) - 5.0 * (*value_mat)(pp + 2, qq + 1) + 4.0 * (*value_mat)(pp + 2, qq + 2) - 1.0 * (*value_mat)(pp + 2, qq + 3) - 0.5 * (*value_mat)(pp + 3, qq) + 1.25 * (*value_mat)(pp + 3, qq + 1) - 1.0 * (*value_mat)(pp + 3, qq + 2) + 0.25 * (*value_mat)(pp + 3, qq + 3);
					bicvar_mat->eg_mat[pp + 1][qq + 1].InterpCoef_mat(3, 2) = 1.25 * (*value_mat)(pp, qq + 1) - 0.5 * (*value_mat)(pp, qq) - 1.0 * (*value_mat)(pp, qq + 2) + 0.25 * (*value_mat)(pp, qq + 3) + 1.5 * (*value_mat)(pp + 1, qq) - 3.75 * (*value_mat)(pp + 1, qq + 1) + 3.0 * (*value_mat)(pp + 1, qq + 2) - 0.75 * (*value_mat)(pp + 1, qq + 3) - 1.5 * (*value_mat)(pp + 2, qq) + 3.75 * (*value_mat)(pp + 2, qq + 1) - 3.0 * (*value_mat)(pp + 2, qq + 2) + 0.75 * (*value_mat)(pp + 2, qq + 3) + 0.5 * (*value_mat)(pp + 3, qq) - 1.25 * (*value_mat)(pp + 3, qq + 1) + 1.0 * (*value_mat)(pp + 3, qq + 2) - 0.25 * (*value_mat)(pp + 3, qq + 3);
					bicvar_mat->eg_mat[pp + 1][qq + 1].InterpCoef_mat(0, 3) = 1.5 * (*value_mat)(pp + 1, qq + 1) - 0.5 * (*value_mat)(pp + 1, qq) - 1.5 * (*value_mat)(pp + 1, qq + 2) + 0.5 * (*value_mat)(pp + 1, qq + 3);
					bicvar_mat->eg_mat[pp + 1][qq + 1].InterpCoef_mat(1, 3) = 0.25 * (*value_mat)(pp, qq) - 0.75 * (*value_mat)(pp, qq + 1) + 0.75 * (*value_mat)(pp, qq + 2) - 0.25 * (*value_mat)(pp, qq + 3) - 0.25 * (*value_mat)(pp + 2, qq) + 0.75 * (*value_mat)(pp + 2, qq + 1) - 0.75 * (*value_mat)(pp + 2, qq + 2) + 0.25 * (*value_mat)(pp + 2, qq + 3);
					bicvar_mat->eg_mat[pp + 1][qq + 1].InterpCoef_mat(2, 3) = 1.5 * (*value_mat)(pp, qq + 1) - 0.5 * (*value_mat)(pp, qq) - 1.5 * (*value_mat)(pp, qq + 2) + 0.5 * (*value_mat)(pp, qq + 3) + 1.25 * (*value_mat)(pp + 1, qq) - 3.75 * (*value_mat)(pp + 1, qq + 1) + 3.75 * (*value_mat)(pp + 1, qq + 2) - 1.25 * (*value_mat)(pp + 1, qq + 3) - 1.0 * (*value_mat)(pp + 2, qq) + 3.0 * (*value_mat)(pp + 2, qq + 1) - 3.0 * (*value_mat)(pp + 2, qq + 2) + 1.0 * (*value_mat)(pp + 2, qq + 3) + 0.25 * (*value_mat)(pp + 3, qq) - 0.75 * (*value_mat)(pp + 3, qq + 1) + 0.75 * (*value_mat)(pp + 3, qq + 2) - 0.25 * (*value_mat)(pp + 3, qq + 3);
					bicvar_mat->eg_mat[pp + 1][qq + 1].InterpCoef_mat(3, 3) = 0.25 * (*value_mat)(pp, qq) - 0.75 * (*value_mat)(pp, qq + 1) + 0.75 * (*value_mat)(pp, qq + 2) - 0.25 * (*value_mat)(pp, qq + 3) - 0.75 * (*value_mat)(pp + 1, qq) + 2.25 * (*value_mat)(pp + 1, qq + 1) - 2.25 * (*value_mat)(pp + 1, qq + 2) + 0.75 * (*value_mat)(pp + 1, qq + 3) + 0.75 * (*value_mat)(pp + 2, qq) - 2.25 * (*value_mat)(pp + 2, qq + 1) + 2.25 * (*value_mat)(pp + 2, qq + 2) - 0.75 * (*value_mat)(pp + 2, qq + 3) - 0.25 * (*value_mat)(pp + 3, qq) + 0.75 * (*value_mat)(pp + 3, qq + 1) - 0.75 * (*value_mat)(pp + 3, qq + 2) + 0.25 * (*value_mat)(pp + 3, qq + 3);
				}
			}
		}
			break;
		case Quintic_Interpolation:
		{
			int data_size_rows = value_mat->rows();
			int data_size_cols = value_mat->cols();
			int data_size_rows_2 = value_mat->rows() / 2 + 1;
			int data_size_cols_2 = value_mat->cols() / 2 + 1;
			double* fft_data = new double[data_size_rows * data_size_cols];

			memcpy(fft_data, value_mat->data(), sizeof(double) * value_mat->size());
			fftw_complex* fft_out = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * data_size_rows * data_size_cols_2);
			fftw_plan planner_cols = fftw_plan_many_dft_r2c(1, &data_size_cols, data_size_rows, fft_data, NULL,
				data_size_rows, 1, fft_out, NULL, data_size_rows, 1, FFTW_ESTIMATE);
			fftw_execute_dft_r2c(planner_cols, fft_data, fft_out);
			fftw_destroy_plan(planner_cols);

			double* fft_data_base_cols = fftw_alloc_real(data_size_cols);
			for (unsigned int i = 0; i < data_size_cols; i++)
			{
				fft_data_base_cols[i] = 0;
			}
			fft_data_base_cols[0] = (11.0 / 20.0);
			fft_data_base_cols[1] = (13.0 / 60.0);
			fft_data_base_cols[2] = (1.0 / 120.0);
			fft_data_base_cols[data_size_cols - 2] = 1.0 / 120.0;
			fft_data_base_cols[data_size_cols - 1] = 13.0 / 60.0;
			fftw_complex* fft_out_base_cols = fftw_alloc_complex(data_size_cols_2);
			fftw_plan plan_base_cols = fftw_plan_dft_r2c_1d(data_size_cols, fft_data_base_cols,
				fft_out_base_cols, FFTW_ESTIMATE);

			fftw_execute(plan_base_cols);
			fftw_destroy_plan(plan_base_cols);
			fftw_free(fft_data_base_cols);

			double* base_cols_value = new double[data_size_cols_2];
			for (unsigned int j = 0; j < data_size_cols_2; ++j)
			{
				base_cols_value[j] = sqrt(fft_out_base_cols[j][0] * fft_out_base_cols[j][0] + fft_out_base_cols[j][1] * fft_out_base_cols[j][1]);
			}
			fftwf_free(fft_out_base_cols);
			for (unsigned int i = 0; i < data_size_rows; ++i)
			{
				for (unsigned int j = 0; j < data_size_cols_2; ++j)
				{
					fft_out[i + j * data_size_rows][0] =
						fft_out[i + j * data_size_rows][0] / base_cols_value[j]
						/ (double)data_size_cols;
					fft_out[i + j * data_size_rows][1] =
						fft_out[i + j * data_size_rows][1] / base_cols_value[j]
						/ (double)data_size_cols;
				}
			}
			fftw_plan planner_cols_inv = fftw_plan_many_dft_c2r(1, &data_size_cols, data_size_rows, fft_out, NULL,
				data_size_rows, 1, fft_data, NULL, data_size_rows, 1, FFTW_ESTIMATE);
			fftw_execute(planner_cols_inv);
			fftw_destroy_plan(planner_cols_inv);
			delete[] base_cols_value;

			fftwf_free(fft_out);
			fft_out = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * data_size_rows_2 * data_size_cols);
			fftw_plan planner_rows = fftw_plan_many_dft_r2c(1, &data_size_rows, data_size_cols, fft_data, NULL,
				1, data_size_rows, fft_out, NULL, 1, data_size_rows_2, FFTW_ESTIMATE);
			fftw_execute_dft_r2c(planner_rows, fft_data, fft_out);
			fftw_destroy_plan(planner_rows);

			double* fft_data_base_rows = fftw_alloc_real(data_size_rows);
			for (unsigned int i = 0; i < data_size_rows; i++)
			{
				fft_data_base_rows[i] = 0;
			}
			fft_data_base_rows[0] = (11.0 / 20.0);
			fft_data_base_rows[1] = (13.0 / 60.0);
			fft_data_base_rows[2] = (1.0 / 120.0);
			fft_data_base_rows[data_size_rows - 2] = 1.0 / 120.0;
			fft_data_base_rows[data_size_rows - 1] = 13.0 / 60.0;
			fftw_complex* fft_out_base_rows = fftw_alloc_complex(data_size_rows_2);
			fftw_plan plan_base_rows = fftw_plan_dft_r2c_1d(data_size_rows, fft_data_base_rows,
				fft_out_base_rows, FFTW_ESTIMATE);

			fftw_execute(plan_base_rows);
			fftw_destroy_plan(plan_base_rows);
			fftw_free(fft_data_base_rows);

			double* base_rows_value = new double[data_size_rows_2];
			for (unsigned int j = 0; j < data_size_rows_2; ++j)
			{
				base_rows_value[j] = sqrt(fft_out_base_rows[j][0] * fft_out_base_rows[j][0] + fft_out_base_rows[j][1] * fft_out_base_rows[j][1]);
			}
			fftwf_free(fft_out_base_rows);
			for (unsigned int i = 0; i < data_size_cols; ++i)
			{
				for (unsigned int j = 0; j < data_size_rows_2; ++j)
				{
					fft_out[i * data_size_rows_2 + j][0] =
						fft_out[i * data_size_rows_2 + j][0] / base_rows_value[j]
						/ (double)data_size_rows;
					fft_out[i * data_size_rows_2 + j][1] =
						fft_out[i * data_size_rows_2 + j][1] / base_rows_value[j]
						/ (double)data_size_rows;
				}
			}
			fftw_plan planner_rows_inv = fftw_plan_many_dft_c2r(1, &data_size_rows, data_size_cols, fft_out, NULL, 1,
				data_size_rows_2, fft_data, NULL, 1, data_size_rows, FFTW_ESTIMATE);
			fftw_execute(planner_rows_inv);
			fftw_destroy_plan(planner_rows_inv);
			delete[] base_rows_value;
			fftw_free(fft_out);
			for (int i = 0; i < data_size_rows; ++i)
			{
				for (int j = 0; j < data_size_cols; ++j)
				{
					bicvar_mat->eg_mat[i][j].valid = false;
				}
			}
#pragma omp parallel for
			for (int i = 2; i < (data_size_rows - 3); ++i)
			{
				for (int j = 2; j < (data_size_cols - 3); ++j)
				{
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(0, 0) = 0.00006944444444444444 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.001805555555555556 * fft_data[(i - 1) + (j - 2) * data_size_rows] + 0.001805555555555556 * fft_data[(i + 2) + (j - 1) * data_size_rows] + 0.004583333333333333 * fft_data[(i - 2) + (j)*data_size_rows] + 0.1191666666666667 * fft_data[(i - 1) + (j)*data_size_rows] + 0.3025 * fft_data[(i)+(j)*data_size_rows] + 0.1191666666666667 * fft_data[(i + 1) + (j)*data_size_rows] + 0.004583333333333333 * fft_data[(i + 2) + (j)*data_size_rows] + 0.001805555555555556 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.04694444444444444 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.004583333333333333 * fft_data[(i)+(j - 2) * data_size_rows] + 0.1191666666666667 * fft_data[(i)+(j + 1) * data_size_rows] + 0.04694444444444444 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.001805555555555556 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.00006944444444444444 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.001805555555555556 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.004583333333333333 * fft_data[(i)+(j + 2) * data_size_rows] + 0.001805555555555556 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.00006944444444444444 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.001805555555555556 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.00006944444444444444 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.001805555555555556 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.04694444444444444 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.1191666666666667 * fft_data[(i)+(j - 1) * data_size_rows] + 0.04694444444444444 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(1, 0) = 0.009027777777777778 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.003472222222222222 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.0003472222222222222 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.02291666666666667 * fft_data[(i - 2) + (j)*data_size_rows] - 0.2291666666666667 * fft_data[(i - 1) + (j)*data_size_rows] + 0.2291666666666667 * fft_data[(i + 1) + (j)*data_size_rows] + 0.02291666666666667 * fft_data[(i + 2) + (j)*data_size_rows] - 0.009027777777777778 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.09027777777777778 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.09027777777777778 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.009027777777777778 * fft_data[(i + 2) + (j + 1) * data_size_rows] - 0.0003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.0003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.0003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] - 0.009027777777777778 * fft_data[(i - 2) + (j - 1) * data_size_rows] - 0.09027777777777778 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.09027777777777778 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(2, 0) = 0.0006944444444444444 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.001388888888888889 * fft_data[(i - 1) + (j - 2) * data_size_rows] + 0.01805555555555556 * fft_data[(i + 2) + (j - 1) * data_size_rows] + 0.04583333333333333 * fft_data[(i - 2) + (j)*data_size_rows] + 0.09166666666666667 * fft_data[(i - 1) + (j)*data_size_rows] - 0.275 * fft_data[(i)+(j)*data_size_rows] + 0.09166666666666667 * fft_data[(i + 1) + (j)*data_size_rows] + 0.04583333333333333 * fft_data[(i + 2) + (j)*data_size_rows] + 0.01805555555555556 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.03611111111111111 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.004166666666666667 * fft_data[(i)+(j - 2) * data_size_rows] - 0.1083333333333333 * fft_data[(i)+(j + 1) * data_size_rows] + 0.03611111111111111 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.01805555555555556 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.0006944444444444444 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.001388888888888889 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.004166666666666667 * fft_data[(i)+(j + 2) * data_size_rows] + 0.001388888888888889 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.0006944444444444444 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.001388888888888889 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.0006944444444444444 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.01805555555555556 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.03611111111111111 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.1083333333333333 * fft_data[(i)+(j - 1) * data_size_rows] + 0.03611111111111111 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(3, 0) = 0.001388888888888889 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.0006944444444444444 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.01805555555555556 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.04583333333333333 * fft_data[(i - 2) + (j)*data_size_rows] + 0.09166666666666667 * fft_data[(i - 1) + (j)*data_size_rows] - 0.09166666666666667 * fft_data[(i + 1) + (j)*data_size_rows] + 0.04583333333333333 * fft_data[(i + 2) + (j)*data_size_rows] - 0.01805555555555556 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.03611111111111111 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.03611111111111111 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.01805555555555556 * fft_data[(i + 2) + (j + 1) * data_size_rows] - 0.0006944444444444444 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.001388888888888889 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.001388888888888889 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.0006944444444444444 * fft_data[(i + 2) + (j + 2) * data_size_rows] - 0.001388888888888889 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.0006944444444444444 * fft_data[(i + 2) + (j - 2) * data_size_rows] - 0.01805555555555556 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.03611111111111111 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.03611111111111111 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(4, 0) = 0.0003472222222222222 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.001388888888888889 * fft_data[(i - 1) + (j - 2) * data_size_rows] + 0.009027777777777778 * fft_data[(i + 2) + (j - 1) * data_size_rows] + 0.02291666666666667 * fft_data[(i - 2) + (j)*data_size_rows] - 0.09166666666666667 * fft_data[(i - 1) + (j)*data_size_rows] + 0.1375 * fft_data[(i)+(j)*data_size_rows] - 0.09166666666666667 * fft_data[(i + 1) + (j)*data_size_rows] + 0.02291666666666667 * fft_data[(i + 2) + (j)*data_size_rows] + 0.009027777777777778 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.03611111111111111 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.002083333333333333 * fft_data[(i)+(j - 2) * data_size_rows] + 0.05416666666666667 * fft_data[(i)+(j + 1) * data_size_rows] - 0.03611111111111111 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.009027777777777778 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.0003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] - 0.001388888888888889 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.002083333333333333 * fft_data[(i)+(j + 2) * data_size_rows] - 0.001388888888888889 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.0003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] - 0.001388888888888889 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.0003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.009027777777777778 * fft_data[(i - 2) + (j - 1) * data_size_rows] - 0.03611111111111111 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.05416666666666667 * fft_data[(i)+(j - 1) * data_size_rows] - 0.03611111111111111 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(5, 0) = 0.0003472222222222222 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.00006944444444444444 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.009027777777777778 * fft_data[(i + 2) + (j - 1) * data_size_rows] + 0.001805555555555556 * fft_data[(i + 3) + (j - 1) * data_size_rows] - 0.004583333333333333 * fft_data[(i - 2) + (j)*data_size_rows] + 0.02291666666666667 * fft_data[(i - 1) + (j)*data_size_rows] - 0.04583333333333333 * fft_data[(i)+(j)*data_size_rows] + 0.04583333333333333 * fft_data[(i + 1) + (j)*data_size_rows] - 0.02291666666666667 * fft_data[(i + 2) + (j)*data_size_rows] + 0.004583333333333333 * fft_data[(i + 3) + (j)*data_size_rows] - 0.001805555555555556 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.009027777777777778 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.0006944444444444444 * fft_data[(i)+(j - 2) * data_size_rows] - 0.01805555555555556 * fft_data[(i)+(j + 1) * data_size_rows] + 0.01805555555555556 * fft_data[(i + 1) + (j + 1) * data_size_rows] - 0.009027777777777778 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.001805555555555556 * fft_data[(i + 3) + (j + 1) * data_size_rows] - 0.00006944444444444444 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.0003472222222222222 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.0006944444444444444 * fft_data[(i)+(j + 2) * data_size_rows] + 0.0006944444444444444 * fft_data[(i + 1) + (j + 2) * data_size_rows] - 0.0003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.00006944444444444444 * fft_data[(i + 3) + (j + 2) * data_size_rows] + 0.0006944444444444444 * fft_data[(i + 1) + (j - 2) * data_size_rows] - 0.0003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.00006944444444444444 * fft_data[(i + 3) + (j - 2) * data_size_rows] - 0.001805555555555556 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.009027777777777778 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.01805555555555556 * fft_data[(i)+(j - 1) * data_size_rows] + 0.01805555555555556 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(0, 1) = 0.003472222222222222 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.009027777777777778 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.0003472222222222222 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.09027777777777778 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.02291666666666667 * fft_data[(i)+(j - 2) * data_size_rows] + 0.2291666666666667 * fft_data[(i)+(j + 1) * data_size_rows] + 0.09027777777777778 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.0003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.009027777777777778 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.02291666666666667 * fft_data[(i)+(j + 2) * data_size_rows] + 0.009027777777777778 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.0003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] - 0.009027777777777778 * fft_data[(i + 1) + (j - 2) * data_size_rows] - 0.0003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i - 2) + (j - 1) * data_size_rows] - 0.09027777777777778 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.2291666666666667 * fft_data[(i)+(j - 1) * data_size_rows] - 0.09027777777777778 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(1, 1) = 0.001736111111111111 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.01736111111111111 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.01736111111111111 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.01736111111111111 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.1736111111111111 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.1736111111111111 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.01736111111111111 * fft_data[(i + 2) + (j + 1) * data_size_rows] - 0.001736111111111111 * fft_data[(i - 2) + (j + 2) * data_size_rows] - 0.01736111111111111 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.01736111111111111 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.001736111111111111 * fft_data[(i + 2) + (j + 2) * data_size_rows] - 0.01736111111111111 * fft_data[(i + 1) + (j - 2) * data_size_rows] - 0.001736111111111111 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.01736111111111111 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.1736111111111111 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.1736111111111111 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(2, 1) = 0.03472222222222222 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.03472222222222222 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.003472222222222222 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.06944444444444444 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.02083333333333333 * fft_data[(i)+(j - 2) * data_size_rows] - 0.2083333333333333 * fft_data[(i)+(j + 1) * data_size_rows] + 0.06944444444444444 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.03472222222222222 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.02083333333333333 * fft_data[(i)+(j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 1) + (j - 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] - 0.03472222222222222 * fft_data[(i - 2) + (j - 1) * data_size_rows] - 0.06944444444444444 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.2083333333333333 * fft_data[(i)+(j - 1) * data_size_rows] - 0.06944444444444444 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(3, 1) = 0.003472222222222222 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.03472222222222222 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.03472222222222222 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.06944444444444444 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.06944444444444444 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.03472222222222222 * fft_data[(i + 2) + (j + 1) * data_size_rows] - 0.003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 1) + (j - 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.03472222222222222 * fft_data[(i - 2) + (j - 1) * data_size_rows] - 0.06944444444444444 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.06944444444444444 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(4, 1) = 0.006944444444444444 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.001736111111111111 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.01736111111111111 * fft_data[(i + 2) + (j - 1) * data_size_rows] + 0.01736111111111111 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.06944444444444444 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.01041666666666667 * fft_data[(i)+(j - 2) * data_size_rows] + 0.1041666666666667 * fft_data[(i)+(j + 1) * data_size_rows] - 0.06944444444444444 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.01736111111111111 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.001736111111111111 * fft_data[(i - 2) + (j + 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.01041666666666667 * fft_data[(i)+(j + 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.001736111111111111 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 1) + (j - 2) * data_size_rows] - 0.001736111111111111 * fft_data[(i + 2) + (j - 2) * data_size_rows] - 0.01736111111111111 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.06944444444444444 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.1041666666666667 * fft_data[(i)+(j - 1) * data_size_rows] + 0.06944444444444444 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(5, 1) = 0.0003472222222222222 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.001736111111111111 * fft_data[(i - 1) + (j - 2) * data_size_rows] + 0.01736111111111111 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.003472222222222222 * fft_data[(i + 3) + (j - 1) * data_size_rows] - 0.003472222222222222 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.01736111111111111 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.003472222222222222 * fft_data[(i)+(j - 2) * data_size_rows] - 0.03472222222222222 * fft_data[(i)+(j + 1) * data_size_rows] + 0.03472222222222222 * fft_data[(i + 1) + (j + 1) * data_size_rows] - 0.01736111111111111 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 3) + (j + 1) * data_size_rows] - 0.0003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.001736111111111111 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i)+(j + 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 1) + (j + 2) * data_size_rows] - 0.001736111111111111 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.0003472222222222222 * fft_data[(i + 3) + (j + 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.001736111111111111 * fft_data[(i + 2) + (j - 2) * data_size_rows] - 0.0003472222222222222 * fft_data[(i + 3) + (j - 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i - 2) + (j - 1) * data_size_rows] - 0.01736111111111111 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.03472222222222222 * fft_data[(i)+(j - 1) * data_size_rows] - 0.03472222222222222 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(0, 2) = 0.0006944444444444444 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.01805555555555556 * fft_data[(i - 1) + (j - 2) * data_size_rows] + 0.001388888888888889 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.004166666666666667 * fft_data[(i - 2) + (j)*data_size_rows] - 0.1083333333333333 * fft_data[(i - 1) + (j)*data_size_rows] - 0.275 * fft_data[(i)+(j)*data_size_rows] - 0.1083333333333333 * fft_data[(i + 1) + (j)*data_size_rows] - 0.004166666666666667 * fft_data[(i + 2) + (j)*data_size_rows] + 0.001388888888888889 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.03611111111111111 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.04583333333333333 * fft_data[(i)+(j - 2) * data_size_rows] + 0.09166666666666667 * fft_data[(i)+(j + 1) * data_size_rows] + 0.03611111111111111 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.001388888888888889 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.0006944444444444444 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.01805555555555556 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.04583333333333333 * fft_data[(i)+(j + 2) * data_size_rows] + 0.01805555555555556 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.0006944444444444444 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.01805555555555556 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.0006944444444444444 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.001388888888888889 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.03611111111111111 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.09166666666666667 * fft_data[(i)+(j - 1) * data_size_rows] + 0.03611111111111111 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(1, 2) = 0.006944444444444444 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.03472222222222222 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.02083333333333333 * fft_data[(i - 2) + (j)*data_size_rows] + 0.2083333333333333 * fft_data[(i - 1) + (j)*data_size_rows] - 0.2083333333333333 * fft_data[(i + 1) + (j)*data_size_rows] - 0.02083333333333333 * fft_data[(i + 2) + (j)*data_size_rows] - 0.006944444444444444 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.06944444444444444 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.06944444444444444 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 2) + (j + 1) * data_size_rows] - 0.003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] - 0.03472222222222222 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.03472222222222222 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.03472222222222222 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 2) + (j - 1) * data_size_rows] - 0.06944444444444444 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.06944444444444444 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(2, 2) = 0.006944444444444444 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i - 1) + (j - 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.04166666666666667 * fft_data[(i - 2) + (j)*data_size_rows] - 0.08333333333333333 * fft_data[(i - 1) + (j)*data_size_rows] + 0.25 * fft_data[(i)+(j)*data_size_rows] - 0.08333333333333333 * fft_data[(i + 1) + (j)*data_size_rows] - 0.04166666666666667 * fft_data[(i + 2) + (j)*data_size_rows] + 0.01388888888888889 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.04166666666666667 * fft_data[(i)+(j - 2) * data_size_rows] - 0.08333333333333333 * fft_data[(i)+(j + 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.01388888888888889 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.04166666666666667 * fft_data[(i)+(j + 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.08333333333333333 * fft_data[(i)+(j - 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(3, 2) = 0.01388888888888889 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i + 2) + (j - 1) * data_size_rows] + 0.04166666666666667 * fft_data[(i - 2) + (j)*data_size_rows] - 0.08333333333333333 * fft_data[(i - 1) + (j)*data_size_rows] + 0.08333333333333333 * fft_data[(i + 1) + (j)*data_size_rows] - 0.04166666666666667 * fft_data[(i + 2) + (j)*data_size_rows] - 0.01388888888888889 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.01388888888888889 * fft_data[(i + 2) + (j + 1) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 2) + (j + 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 2) + (j - 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(4, 2) = 0.003472222222222222 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i - 1) + (j - 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.02083333333333333 * fft_data[(i - 2) + (j)*data_size_rows] + 0.08333333333333333 * fft_data[(i - 1) + (j)*data_size_rows] - 0.125 * fft_data[(i)+(j)*data_size_rows] + 0.08333333333333333 * fft_data[(i + 1) + (j)*data_size_rows] - 0.02083333333333333 * fft_data[(i + 2) + (j)*data_size_rows] + 0.006944444444444444 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.02083333333333333 * fft_data[(i)+(j - 2) * data_size_rows] + 0.04166666666666667 * fft_data[(i)+(j + 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.02083333333333333 * fft_data[(i)+(j + 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 2) + (j - 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.04166666666666667 * fft_data[(i)+(j - 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(5, 2) = 0.003472222222222222 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.0006944444444444444 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 2) + (j - 1) * data_size_rows] + 0.001388888888888889 * fft_data[(i + 3) + (j - 1) * data_size_rows] + 0.004166666666666667 * fft_data[(i - 2) + (j)*data_size_rows] - 0.02083333333333333 * fft_data[(i - 1) + (j)*data_size_rows] + 0.04166666666666667 * fft_data[(i)+(j)*data_size_rows] - 0.04166666666666667 * fft_data[(i + 1) + (j)*data_size_rows] + 0.02083333333333333 * fft_data[(i + 2) + (j)*data_size_rows] - 0.004166666666666667 * fft_data[(i + 3) + (j)*data_size_rows] - 0.001388888888888889 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.006944444444444444 * fft_data[(i)+(j - 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i)+(j + 1) * data_size_rows] + 0.01388888888888889 * fft_data[(i + 1) + (j + 1) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.001388888888888889 * fft_data[(i + 3) + (j + 1) * data_size_rows] - 0.0006944444444444444 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i)+(j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 1) + (j + 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.0006944444444444444 * fft_data[(i + 3) + (j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 1) + (j - 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.0006944444444444444 * fft_data[(i + 3) + (j - 2) * data_size_rows] - 0.001388888888888889 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.01388888888888889 * fft_data[(i)+(j - 1) * data_size_rows] + 0.01388888888888889 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(0, 3) = 0.001388888888888889 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.01805555555555556 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.0006944444444444444 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.001388888888888889 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.03611111111111111 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.04583333333333333 * fft_data[(i)+(j - 2) * data_size_rows] - 0.09166666666666667 * fft_data[(i)+(j + 1) * data_size_rows] - 0.03611111111111111 * fft_data[(i + 1) + (j + 1) * data_size_rows] - 0.001388888888888889 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.0006944444444444444 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.01805555555555556 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.04583333333333333 * fft_data[(i)+(j + 2) * data_size_rows] + 0.01805555555555556 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.0006944444444444444 * fft_data[(i + 2) + (j + 2) * data_size_rows] - 0.01805555555555556 * fft_data[(i + 1) + (j - 2) * data_size_rows] - 0.0006944444444444444 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.001388888888888889 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.03611111111111111 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.09166666666666667 * fft_data[(i)+(j - 1) * data_size_rows] + 0.03611111111111111 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(1, 3) = 0.003472222222222222 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.03472222222222222 * fft_data[(i - 1) + (j - 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 2) + (j - 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.06944444444444444 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.06944444444444444 * fft_data[(i + 1) + (j + 1) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 2) + (j + 1) * data_size_rows] - 0.003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] - 0.03472222222222222 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.03472222222222222 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] - 0.03472222222222222 * fft_data[(i + 1) + (j - 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 2) + (j - 1) * data_size_rows] - 0.06944444444444444 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.06944444444444444 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(2, 3) = 0.01388888888888889 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.01388888888888889 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.04166666666666667 * fft_data[(i)+(j - 2) * data_size_rows] + 0.08333333333333333 * fft_data[(i)+(j + 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i + 1) + (j + 1) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.04166666666666667 * fft_data[(i)+(j + 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 2) + (j + 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 1) + (j - 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.08333333333333333 * fft_data[(i)+(j - 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(3, 3) = 0.006944444444444444 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i - 1) + (j - 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i + 2) + (j - 1) * data_size_rows] + 0.01388888888888889 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i + 1) + (j + 1) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 2) + (j + 1) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i + 1) + (j - 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 2) + (j - 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(4, 3) = 0.01388888888888889 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.02083333333333333 * fft_data[(i)+(j - 2) * data_size_rows] - 0.04166666666666667 * fft_data[(i)+(j + 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i + 1) + (j + 1) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.02083333333333333 * fft_data[(i)+(j + 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i + 1) + (j - 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 2) + (j - 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.04166666666666667 * fft_data[(i)+(j - 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(5, 3) = 0.0006944444444444444 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 2) + (j - 1) * data_size_rows] + 0.001388888888888889 * fft_data[(i + 3) + (j - 1) * data_size_rows] + 0.001388888888888889 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i)+(j - 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i)+(j + 1) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 2) + (j + 1) * data_size_rows] - 0.001388888888888889 * fft_data[(i + 3) + (j + 1) * data_size_rows] - 0.0006944444444444444 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i)+(j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 1) + (j + 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.0006944444444444444 * fft_data[(i + 3) + (j + 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] - 0.0006944444444444444 * fft_data[(i + 3) + (j - 2) * data_size_rows] - 0.001388888888888889 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.01388888888888889 * fft_data[(i)+(j - 1) * data_size_rows] + 0.01388888888888889 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(0, 4) = 0.0003472222222222222 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.009027777777777778 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.001388888888888889 * fft_data[(i + 2) + (j - 1) * data_size_rows] + 0.002083333333333333 * fft_data[(i - 2) + (j)*data_size_rows] + 0.05416666666666667 * fft_data[(i - 1) + (j)*data_size_rows] + 0.1375 * fft_data[(i)+(j)*data_size_rows] + 0.05416666666666667 * fft_data[(i + 1) + (j)*data_size_rows] + 0.002083333333333333 * fft_data[(i + 2) + (j)*data_size_rows] - 0.001388888888888889 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.03611111111111111 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.02291666666666667 * fft_data[(i)+(j - 2) * data_size_rows] - 0.09166666666666667 * fft_data[(i)+(j + 1) * data_size_rows] - 0.03611111111111111 * fft_data[(i + 1) + (j + 1) * data_size_rows] - 0.001388888888888889 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.0003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.009027777777777778 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.02291666666666667 * fft_data[(i)+(j + 2) * data_size_rows] + 0.009027777777777778 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.0003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.009027777777777778 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.0003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] - 0.001388888888888889 * fft_data[(i - 2) + (j - 1) * data_size_rows] - 0.03611111111111111 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.09166666666666667 * fft_data[(i)+(j - 1) * data_size_rows] - 0.03611111111111111 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(1, 4) = 0.1041666666666667 * fft_data[(i + 1) + (j)*data_size_rows] - 0.01736111111111111 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.01041666666666667 * fft_data[(i - 2) + (j)*data_size_rows] - 0.1041666666666667 * fft_data[(i - 1) + (j)*data_size_rows] - 0.001736111111111111 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.01041666666666667 * fft_data[(i + 2) + (j)*data_size_rows] + 0.006944444444444444 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.06944444444444444 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.06944444444444444 * fft_data[(i + 1) + (j + 1) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 2) + (j + 1) * data_size_rows] - 0.001736111111111111 * fft_data[(i - 2) + (j + 2) * data_size_rows] - 0.01736111111111111 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.01736111111111111 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.001736111111111111 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.01736111111111111 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.001736111111111111 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.06944444444444444 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.06944444444444444 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(2, 4) = 0.003472222222222222 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 2) + (j - 1) * data_size_rows] + 0.02083333333333333 * fft_data[(i - 2) + (j)*data_size_rows] + 0.04166666666666667 * fft_data[(i - 1) + (j)*data_size_rows] - 0.125 * fft_data[(i)+(j)*data_size_rows] + 0.04166666666666667 * fft_data[(i + 1) + (j)*data_size_rows] + 0.02083333333333333 * fft_data[(i + 2) + (j)*data_size_rows] - 0.01388888888888889 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.02083333333333333 * fft_data[(i)+(j - 2) * data_size_rows] + 0.08333333333333333 * fft_data[(i)+(j + 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i + 1) + (j + 1) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.02083333333333333 * fft_data[(i)+(j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i - 2) + (j - 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.08333333333333333 * fft_data[(i)+(j - 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(3, 4) = 0.006944444444444444 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.02083333333333333 * fft_data[(i - 2) + (j)*data_size_rows] + 0.04166666666666667 * fft_data[(i - 1) + (j)*data_size_rows] - 0.04166666666666667 * fft_data[(i + 1) + (j)*data_size_rows] + 0.02083333333333333 * fft_data[(i + 2) + (j)*data_size_rows] + 0.01388888888888889 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i + 1) + (j + 1) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 2) + (j + 1) * data_size_rows] - 0.003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i - 2) + (j - 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(4, 4) = 0.001736111111111111 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 2) + (j - 1) * data_size_rows] + 0.01041666666666667 * fft_data[(i - 2) + (j)*data_size_rows] - 0.04166666666666667 * fft_data[(i - 1) + (j)*data_size_rows] + 0.0625 * fft_data[(i)+(j)*data_size_rows] - 0.04166666666666667 * fft_data[(i + 1) + (j)*data_size_rows] + 0.01041666666666667 * fft_data[(i + 2) + (j)*data_size_rows] - 0.006944444444444444 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.01041666666666667 * fft_data[(i)+(j - 2) * data_size_rows] - 0.04166666666666667 * fft_data[(i)+(j + 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i + 1) + (j + 1) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.001736111111111111 * fft_data[(i - 2) + (j + 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.01041666666666667 * fft_data[(i)+(j + 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.001736111111111111 * fft_data[(i + 2) + (j + 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.001736111111111111 * fft_data[(i + 2) + (j - 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.04166666666666667 * fft_data[(i)+(j - 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(5, 4) = 0.001736111111111111 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.0003472222222222222 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.001388888888888889 * fft_data[(i + 3) + (j - 1) * data_size_rows] - 0.002083333333333333 * fft_data[(i - 2) + (j)*data_size_rows] + 0.01041666666666667 * fft_data[(i - 1) + (j)*data_size_rows] - 0.02083333333333333 * fft_data[(i)+(j)*data_size_rows] + 0.02083333333333333 * fft_data[(i + 1) + (j)*data_size_rows] - 0.01041666666666667 * fft_data[(i + 2) + (j)*data_size_rows] + 0.002083333333333333 * fft_data[(i + 3) + (j)*data_size_rows] + 0.001388888888888889 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.003472222222222222 * fft_data[(i)+(j - 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i)+(j + 1) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 2) + (j + 1) * data_size_rows] - 0.001388888888888889 * fft_data[(i + 3) + (j + 1) * data_size_rows] - 0.0003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.001736111111111111 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i)+(j + 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 1) + (j + 2) * data_size_rows] - 0.001736111111111111 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.0003472222222222222 * fft_data[(i + 3) + (j + 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 1) + (j - 2) * data_size_rows] - 0.001736111111111111 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.0003472222222222222 * fft_data[(i + 3) + (j - 2) * data_size_rows] + 0.001388888888888889 * fft_data[(i - 2) + (j - 1) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.01388888888888889 * fft_data[(i)+(j - 1) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(0, 5) = 0.0003472222222222222 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.001805555555555556 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.00006944444444444444 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.0006944444444444444 * fft_data[(i - 2) + (j)*data_size_rows] - 0.01805555555555556 * fft_data[(i - 1) + (j)*data_size_rows] - 0.04583333333333333 * fft_data[(i)+(j)*data_size_rows] - 0.01805555555555556 * fft_data[(i + 1) + (j)*data_size_rows] - 0.0006944444444444444 * fft_data[(i + 2) + (j)*data_size_rows] + 0.0006944444444444444 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.01805555555555556 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.004583333333333333 * fft_data[(i)+(j - 2) * data_size_rows] + 0.04583333333333333 * fft_data[(i)+(j + 1) * data_size_rows] + 0.01805555555555556 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.0006944444444444444 * fft_data[(i + 2) + (j + 1) * data_size_rows] - 0.0003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] - 0.009027777777777778 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.02291666666666667 * fft_data[(i)+(j + 2) * data_size_rows] - 0.009027777777777778 * fft_data[(i + 1) + (j + 2) * data_size_rows] - 0.0003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] - 0.001805555555555556 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.00006944444444444444 * fft_data[(i - 2) + (j + 3) * data_size_rows] + 0.001805555555555556 * fft_data[(i - 1) + (j + 3) * data_size_rows] + 0.004583333333333333 * fft_data[(i)+(j + 3) * data_size_rows] + 0.001805555555555556 * fft_data[(i + 1) + (j + 3) * data_size_rows] + 0.00006944444444444444 * fft_data[(i + 2) + (j + 3) * data_size_rows] - 0.00006944444444444444 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.0003472222222222222 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.009027777777777778 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.02291666666666667 * fft_data[(i)+(j - 1) * data_size_rows] + 0.009027777777777778 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(1, 5) = 0.0003472222222222222 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i - 1) + (j - 2) * data_size_rows] + 0.001736111111111111 * fft_data[(i + 2) + (j - 1) * data_size_rows] + 0.003472222222222222 * fft_data[(i - 2) + (j)*data_size_rows] + 0.03472222222222222 * fft_data[(i - 1) + (j)*data_size_rows] - 0.03472222222222222 * fft_data[(i + 1) + (j)*data_size_rows] - 0.003472222222222222 * fft_data[(i + 2) + (j)*data_size_rows] - 0.003472222222222222 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.03472222222222222 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.03472222222222222 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.001736111111111111 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.01736111111111111 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.01736111111111111 * fft_data[(i + 1) + (j + 2) * data_size_rows] - 0.001736111111111111 * fft_data[(i + 2) + (j + 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i + 1) + (j - 2) * data_size_rows] - 0.0003472222222222222 * fft_data[(i - 2) + (j + 3) * data_size_rows] - 0.003472222222222222 * fft_data[(i - 1) + (j + 3) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 1) + (j + 3) * data_size_rows] + 0.0003472222222222222 * fft_data[(i + 2) + (j + 3) * data_size_rows] - 0.0003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] - 0.001736111111111111 * fft_data[(i - 2) + (j - 1) * data_size_rows] - 0.01736111111111111 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.01736111111111111 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(2, 5) = 0.003472222222222222 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.001388888888888889 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.0006944444444444444 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 2) + (j)*data_size_rows] - 0.01388888888888889 * fft_data[(i - 1) + (j)*data_size_rows] + 0.04166666666666667 * fft_data[(i)+(j)*data_size_rows] - 0.01388888888888889 * fft_data[(i + 1) + (j)*data_size_rows] - 0.006944444444444444 * fft_data[(i + 2) + (j)*data_size_rows] + 0.006944444444444444 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.01388888888888889 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.004166666666666667 * fft_data[(i)+(j - 2) * data_size_rows] - 0.04166666666666667 * fft_data[(i)+(j + 1) * data_size_rows] + 0.01388888888888889 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 2) + (j + 1) * data_size_rows] - 0.003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.02083333333333333 * fft_data[(i)+(j + 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 1) + (j + 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] - 0.001388888888888889 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.0006944444444444444 * fft_data[(i - 2) + (j + 3) * data_size_rows] + 0.001388888888888889 * fft_data[(i - 1) + (j + 3) * data_size_rows] - 0.004166666666666667 * fft_data[(i)+(j + 3) * data_size_rows] + 0.001388888888888889 * fft_data[(i + 1) + (j + 3) * data_size_rows] + 0.0006944444444444444 * fft_data[(i + 2) + (j + 3) * data_size_rows] - 0.0006944444444444444 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.02083333333333333 * fft_data[(i)+(j - 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(3, 5) = 0.0006944444444444444 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.001388888888888889 * fft_data[(i - 1) + (j - 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j - 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 2) + (j)*data_size_rows] - 0.01388888888888889 * fft_data[(i - 1) + (j)*data_size_rows] + 0.01388888888888889 * fft_data[(i + 1) + (j)*data_size_rows] - 0.006944444444444444 * fft_data[(i + 2) + (j)*data_size_rows] - 0.006944444444444444 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.01388888888888889 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 1) + (j + 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.001388888888888889 * fft_data[(i + 1) + (j - 2) * data_size_rows] - 0.0006944444444444444 * fft_data[(i - 2) + (j + 3) * data_size_rows] + 0.001388888888888889 * fft_data[(i - 1) + (j + 3) * data_size_rows] - 0.001388888888888889 * fft_data[(i + 1) + (j + 3) * data_size_rows] + 0.0006944444444444444 * fft_data[(i + 2) + (j + 3) * data_size_rows] - 0.0006944444444444444 * fft_data[(i + 2) + (j - 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(4, 5) = 0.001388888888888889 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.0003472222222222222 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.001736111111111111 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.003472222222222222 * fft_data[(i - 2) + (j)*data_size_rows] + 0.01388888888888889 * fft_data[(i - 1) + (j)*data_size_rows] - 0.02083333333333333 * fft_data[(i)+(j)*data_size_rows] + 0.01388888888888889 * fft_data[(i + 1) + (j)*data_size_rows] - 0.003472222222222222 * fft_data[(i + 2) + (j)*data_size_rows] + 0.003472222222222222 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.01388888888888889 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.002083333333333333 * fft_data[(i)+(j - 2) * data_size_rows] + 0.02083333333333333 * fft_data[(i)+(j + 1) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j + 1) * data_size_rows] - 0.001736111111111111 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.01041666666666667 * fft_data[(i)+(j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 1) + (j + 2) * data_size_rows] - 0.001736111111111111 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.001388888888888889 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.0003472222222222222 * fft_data[(i - 2) + (j + 3) * data_size_rows] - 0.001388888888888889 * fft_data[(i - 1) + (j + 3) * data_size_rows] + 0.002083333333333333 * fft_data[(i)+(j + 3) * data_size_rows] - 0.001388888888888889 * fft_data[(i + 1) + (j + 3) * data_size_rows] + 0.0003472222222222222 * fft_data[(i + 2) + (j + 3) * data_size_rows] - 0.0003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.001736111111111111 * fft_data[(i - 2) + (j - 1) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.01041666666666667 * fft_data[(i)+(j - 1) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(5, 5) = 0.00006944444444444444 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.0003472222222222222 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.001736111111111111 * fft_data[(i + 2) + (j - 1) * data_size_rows] + 0.0003472222222222222 * fft_data[(i + 3) + (j - 1) * data_size_rows] + 0.0006944444444444444 * fft_data[(i - 2) + (j)*data_size_rows] - 0.003472222222222222 * fft_data[(i - 1) + (j)*data_size_rows] + 0.006944444444444444 * fft_data[(i)+(j)*data_size_rows] - 0.006944444444444444 * fft_data[(i + 1) + (j)*data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j)*data_size_rows] - 0.0006944444444444444 * fft_data[(i + 3) + (j)*data_size_rows] - 0.0006944444444444444 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.003472222222222222 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.0006944444444444444 * fft_data[(i)+(j - 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i)+(j + 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 1) + (j + 1) * data_size_rows] - 0.003472222222222222 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.0006944444444444444 * fft_data[(i + 3) + (j + 1) * data_size_rows] + 0.0003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] - 0.001736111111111111 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i)+(j + 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.001736111111111111 * fft_data[(i + 2) + (j + 2) * data_size_rows] - 0.0003472222222222222 * fft_data[(i + 3) + (j + 2) * data_size_rows] - 0.0006944444444444444 * fft_data[(i + 1) + (j - 2) * data_size_rows] - 0.00006944444444444444 * fft_data[(i - 2) + (j + 3) * data_size_rows] + 0.0003472222222222222 * fft_data[(i - 1) + (j + 3) * data_size_rows] - 0.0006944444444444444 * fft_data[(i)+(j + 3) * data_size_rows] + 0.0006944444444444444 * fft_data[(i + 1) + (j + 3) * data_size_rows] - 0.0003472222222222222 * fft_data[(i + 2) + (j + 3) * data_size_rows] + 0.00006944444444444444 * fft_data[(i + 3) + (j + 3) * data_size_rows] + 0.0003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] - 0.00006944444444444444 * fft_data[(i + 3) + (j - 2) * data_size_rows] - 0.0003472222222222222 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.001736111111111111 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.003472222222222222 * fft_data[(i)+(j - 1) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 1) + (j - 1) * data_size_rows];

					bicvar_mat->eg_mat[i][j].valid = true;
				}
			}

			delete[] fft_data;
		}
			break;
		default:
		{

			int data_size_rows = value_mat->rows();
			int data_size_cols = value_mat->cols();
			int data_size_rows_2 = value_mat->rows() / 2 + 1;
			int data_size_cols_2 = value_mat->cols() / 2 + 1;
			double* fft_data = new double[data_size_rows * data_size_cols];

			memcpy(fft_data, value_mat->data(), sizeof(double)* value_mat->size());
			fftw_complex* fft_out = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * data_size_rows * data_size_cols_2);
			fftw_plan planner_cols = fftw_plan_many_dft_r2c(1, &data_size_cols, data_size_rows, fft_data, NULL,
				data_size_rows, 1, fft_out, NULL, data_size_rows, 1, FFTW_ESTIMATE);
			fftw_execute_dft_r2c(planner_cols, fft_data, fft_out);
			fftw_destroy_plan(planner_cols);

			double* fft_data_base_cols = fftw_alloc_real(data_size_cols);
			for (unsigned int i = 0; i < data_size_cols; i++)
			{
				fft_data_base_cols[i] = 0;
			}
			fft_data_base_cols[0] = (11.0 / 20.0);
			fft_data_base_cols[1] = (13.0 / 60.0);
			fft_data_base_cols[2] = (1.0 / 120.0);
			fft_data_base_cols[data_size_cols - 2] = 1.0 / 120.0;
			fft_data_base_cols[data_size_cols - 1] = 13.0 / 60.0;
			fftw_complex* fft_out_base_cols = fftw_alloc_complex(data_size_cols_2);
			fftw_plan plan_base_cols = fftw_plan_dft_r2c_1d(data_size_cols, fft_data_base_cols,
				fft_out_base_cols, FFTW_ESTIMATE);

			fftw_execute(plan_base_cols);
			fftw_destroy_plan(plan_base_cols);
			fftw_free(fft_data_base_cols);

			double* base_cols_value = new double[data_size_cols_2];
			for (unsigned int j = 0; j < data_size_cols_2; ++j)
			{
				base_cols_value[j] = sqrt(fft_out_base_cols[j][0] * fft_out_base_cols[j][0] + fft_out_base_cols[j][1] * fft_out_base_cols[j][1]);
			}
			fftw_free(fft_out_base_cols);
			for (unsigned int i = 0; i < data_size_rows; ++i)
			{
				for (unsigned int j = 0; j < data_size_cols_2; ++j)
				{
					fft_out[i + j * data_size_rows][0] =
						fft_out[i + j * data_size_rows][0] / base_cols_value[j]
						/ (double)data_size_cols;
					fft_out[i + j * data_size_rows][1] =
						fft_out[i + j * data_size_rows][1] / base_cols_value[j]
						/ (double)data_size_cols;
				}
			}
			fftw_plan planner_cols_inv = fftw_plan_many_dft_c2r(1, &data_size_cols, data_size_rows, fft_out, NULL,
				data_size_rows, 1, fft_data, NULL, data_size_rows, 1, FFTW_ESTIMATE);
			fftw_execute(planner_cols_inv);
			fftw_destroy_plan(planner_cols_inv);
			delete[] base_cols_value;

			fftwf_free(fft_out);
			fft_out = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * data_size_rows_2 * data_size_cols);
			fftw_plan planner_rows = fftw_plan_many_dft_r2c(1, &data_size_rows, data_size_cols, fft_data, NULL,
				1, data_size_rows, fft_out, NULL, 1, data_size_rows_2, FFTW_ESTIMATE);
			fftw_execute_dft_r2c(planner_rows, fft_data, fft_out);
			fftw_destroy_plan(planner_rows);

			double* fft_data_base_rows = fftw_alloc_real(data_size_rows);
			for (unsigned int i = 0; i < data_size_rows; i++)
			{
				fft_data_base_rows[i] = 0;
			}
			fft_data_base_rows[0] = (11.0 / 20.0);
			fft_data_base_rows[1] = (13.0 / 60.0);
			fft_data_base_rows[2] = (1.0 / 120.0);
			fft_data_base_rows[data_size_rows - 2] = 1.0 / 120.0;
			fft_data_base_rows[data_size_rows - 1] = 13.0 / 60.0;
			fftw_complex* fft_out_base_rows = fftw_alloc_complex(data_size_rows_2);
			fftw_plan plan_base_rows = fftw_plan_dft_r2c_1d(data_size_rows, fft_data_base_rows,
				fft_out_base_rows, FFTW_ESTIMATE);

			fftw_execute(plan_base_rows);
			fftw_destroy_plan(plan_base_rows);
			fftw_free(fft_data_base_rows);

			double* base_rows_value = new double[data_size_rows_2];
			for (unsigned int j = 0; j < data_size_rows_2; ++j)
			{
				base_rows_value[j] = sqrt(fft_out_base_rows[j][0] * fft_out_base_rows[j][0] + fft_out_base_rows[j][1] * fft_out_base_rows[j][1]);
			}
			fftw_free(fft_out_base_rows);
			for (unsigned int i = 0; i < data_size_cols; ++i)
			{
				for (unsigned int j = 0; j < data_size_rows_2; ++j)
				{
					fft_out[i * data_size_rows_2 + j][0] =
						fft_out[i * data_size_rows_2 + j][0] / base_rows_value[j]
						/ (double)data_size_rows;
					fft_out[i * data_size_rows_2 + j][1] =
						fft_out[i * data_size_rows_2 + j][1] / base_rows_value[j]
						/ (double)data_size_rows;
				}
			}
			fftw_plan planner_rows_inv = fftw_plan_many_dft_c2r(1, &data_size_rows, data_size_cols, fft_out, NULL, 1,
				data_size_rows_2, fft_data, NULL, 1, data_size_rows, FFTW_ESTIMATE);
			fftw_execute(planner_rows_inv);
			fftw_destroy_plan(planner_rows_inv);
			delete[] base_rows_value;
			fftw_free(fft_out);
			for (int i = 0; i < data_size_rows; ++i)
			{
				for (int j = 0; j < data_size_cols; ++j)
				{
					bicvar_mat->eg_mat[i][j].valid = false;
				}
			}
			for (int i = 2; i < (data_size_rows - 3); ++i)
			{
				for (int j = 2; j < (data_size_cols - 3); ++j)
				{
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(0, 0) = 0.00006944444444444444 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.001805555555555556 * fft_data[(i - 1) + (j - 2) * data_size_rows] + 0.001805555555555556 * fft_data[(i + 2) + (j - 1) * data_size_rows] + 0.004583333333333333 * fft_data[(i - 2) + (j)*data_size_rows] + 0.1191666666666667 * fft_data[(i - 1) + (j)*data_size_rows] + 0.3025 * fft_data[(i)+(j)*data_size_rows] + 0.1191666666666667 * fft_data[(i + 1) + (j)*data_size_rows] + 0.004583333333333333 * fft_data[(i + 2) + (j)*data_size_rows] + 0.001805555555555556 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.04694444444444444 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.004583333333333333 * fft_data[(i)+(j - 2) * data_size_rows] + 0.1191666666666667 * fft_data[(i)+(j + 1) * data_size_rows] + 0.04694444444444444 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.001805555555555556 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.00006944444444444444 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.001805555555555556 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.004583333333333333 * fft_data[(i)+(j + 2) * data_size_rows] + 0.001805555555555556 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.00006944444444444444 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.001805555555555556 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.00006944444444444444 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.001805555555555556 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.04694444444444444 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.1191666666666667 * fft_data[(i)+(j - 1) * data_size_rows] + 0.04694444444444444 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(1, 0) = 0.009027777777777778 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.003472222222222222 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.0003472222222222222 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.02291666666666667 * fft_data[(i - 2) + (j)*data_size_rows] - 0.2291666666666667 * fft_data[(i - 1) + (j)*data_size_rows] + 0.2291666666666667 * fft_data[(i + 1) + (j)*data_size_rows] + 0.02291666666666667 * fft_data[(i + 2) + (j)*data_size_rows] - 0.009027777777777778 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.09027777777777778 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.09027777777777778 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.009027777777777778 * fft_data[(i + 2) + (j + 1) * data_size_rows] - 0.0003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.0003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.0003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] - 0.009027777777777778 * fft_data[(i - 2) + (j - 1) * data_size_rows] - 0.09027777777777778 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.09027777777777778 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(2, 0) = 0.0006944444444444444 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.001388888888888889 * fft_data[(i - 1) + (j - 2) * data_size_rows] + 0.01805555555555556 * fft_data[(i + 2) + (j - 1) * data_size_rows] + 0.04583333333333333 * fft_data[(i - 2) + (j)*data_size_rows] + 0.09166666666666667 * fft_data[(i - 1) + (j)*data_size_rows] - 0.275 * fft_data[(i)+(j)*data_size_rows] + 0.09166666666666667 * fft_data[(i + 1) + (j)*data_size_rows] + 0.04583333333333333 * fft_data[(i + 2) + (j)*data_size_rows] + 0.01805555555555556 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.03611111111111111 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.004166666666666667 * fft_data[(i)+(j - 2) * data_size_rows] - 0.1083333333333333 * fft_data[(i)+(j + 1) * data_size_rows] + 0.03611111111111111 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.01805555555555556 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.0006944444444444444 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.001388888888888889 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.004166666666666667 * fft_data[(i)+(j + 2) * data_size_rows] + 0.001388888888888889 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.0006944444444444444 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.001388888888888889 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.0006944444444444444 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.01805555555555556 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.03611111111111111 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.1083333333333333 * fft_data[(i)+(j - 1) * data_size_rows] + 0.03611111111111111 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(3, 0) = 0.001388888888888889 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.0006944444444444444 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.01805555555555556 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.04583333333333333 * fft_data[(i - 2) + (j)*data_size_rows] + 0.09166666666666667 * fft_data[(i - 1) + (j)*data_size_rows] - 0.09166666666666667 * fft_data[(i + 1) + (j)*data_size_rows] + 0.04583333333333333 * fft_data[(i + 2) + (j)*data_size_rows] - 0.01805555555555556 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.03611111111111111 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.03611111111111111 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.01805555555555556 * fft_data[(i + 2) + (j + 1) * data_size_rows] - 0.0006944444444444444 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.001388888888888889 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.001388888888888889 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.0006944444444444444 * fft_data[(i + 2) + (j + 2) * data_size_rows] - 0.001388888888888889 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.0006944444444444444 * fft_data[(i + 2) + (j - 2) * data_size_rows] - 0.01805555555555556 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.03611111111111111 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.03611111111111111 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(4, 0) = 0.0003472222222222222 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.001388888888888889 * fft_data[(i - 1) + (j - 2) * data_size_rows] + 0.009027777777777778 * fft_data[(i + 2) + (j - 1) * data_size_rows] + 0.02291666666666667 * fft_data[(i - 2) + (j)*data_size_rows] - 0.09166666666666667 * fft_data[(i - 1) + (j)*data_size_rows] + 0.1375 * fft_data[(i)+(j)*data_size_rows] - 0.09166666666666667 * fft_data[(i + 1) + (j)*data_size_rows] + 0.02291666666666667 * fft_data[(i + 2) + (j)*data_size_rows] + 0.009027777777777778 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.03611111111111111 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.002083333333333333 * fft_data[(i)+(j - 2) * data_size_rows] + 0.05416666666666667 * fft_data[(i)+(j + 1) * data_size_rows] - 0.03611111111111111 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.009027777777777778 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.0003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] - 0.001388888888888889 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.002083333333333333 * fft_data[(i)+(j + 2) * data_size_rows] - 0.001388888888888889 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.0003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] - 0.001388888888888889 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.0003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.009027777777777778 * fft_data[(i - 2) + (j - 1) * data_size_rows] - 0.03611111111111111 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.05416666666666667 * fft_data[(i)+(j - 1) * data_size_rows] - 0.03611111111111111 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(5, 0) = 0.0003472222222222222 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.00006944444444444444 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.009027777777777778 * fft_data[(i + 2) + (j - 1) * data_size_rows] + 0.001805555555555556 * fft_data[(i + 3) + (j - 1) * data_size_rows] - 0.004583333333333333 * fft_data[(i - 2) + (j)*data_size_rows] + 0.02291666666666667 * fft_data[(i - 1) + (j)*data_size_rows] - 0.04583333333333333 * fft_data[(i)+(j)*data_size_rows] + 0.04583333333333333 * fft_data[(i + 1) + (j)*data_size_rows] - 0.02291666666666667 * fft_data[(i + 2) + (j)*data_size_rows] + 0.004583333333333333 * fft_data[(i + 3) + (j)*data_size_rows] - 0.001805555555555556 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.009027777777777778 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.0006944444444444444 * fft_data[(i)+(j - 2) * data_size_rows] - 0.01805555555555556 * fft_data[(i)+(j + 1) * data_size_rows] + 0.01805555555555556 * fft_data[(i + 1) + (j + 1) * data_size_rows] - 0.009027777777777778 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.001805555555555556 * fft_data[(i + 3) + (j + 1) * data_size_rows] - 0.00006944444444444444 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.0003472222222222222 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.0006944444444444444 * fft_data[(i)+(j + 2) * data_size_rows] + 0.0006944444444444444 * fft_data[(i + 1) + (j + 2) * data_size_rows] - 0.0003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.00006944444444444444 * fft_data[(i + 3) + (j + 2) * data_size_rows] + 0.0006944444444444444 * fft_data[(i + 1) + (j - 2) * data_size_rows] - 0.0003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.00006944444444444444 * fft_data[(i + 3) + (j - 2) * data_size_rows] - 0.001805555555555556 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.009027777777777778 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.01805555555555556 * fft_data[(i)+(j - 1) * data_size_rows] + 0.01805555555555556 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(0, 1) = 0.003472222222222222 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.009027777777777778 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.0003472222222222222 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.09027777777777778 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.02291666666666667 * fft_data[(i)+(j - 2) * data_size_rows] + 0.2291666666666667 * fft_data[(i)+(j + 1) * data_size_rows] + 0.09027777777777778 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.0003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.009027777777777778 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.02291666666666667 * fft_data[(i)+(j + 2) * data_size_rows] + 0.009027777777777778 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.0003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] - 0.009027777777777778 * fft_data[(i + 1) + (j - 2) * data_size_rows] - 0.0003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i - 2) + (j - 1) * data_size_rows] - 0.09027777777777778 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.2291666666666667 * fft_data[(i)+(j - 1) * data_size_rows] - 0.09027777777777778 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(1, 1) = 0.001736111111111111 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.01736111111111111 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.01736111111111111 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.01736111111111111 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.1736111111111111 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.1736111111111111 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.01736111111111111 * fft_data[(i + 2) + (j + 1) * data_size_rows] - 0.001736111111111111 * fft_data[(i - 2) + (j + 2) * data_size_rows] - 0.01736111111111111 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.01736111111111111 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.001736111111111111 * fft_data[(i + 2) + (j + 2) * data_size_rows] - 0.01736111111111111 * fft_data[(i + 1) + (j - 2) * data_size_rows] - 0.001736111111111111 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.01736111111111111 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.1736111111111111 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.1736111111111111 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(2, 1) = 0.03472222222222222 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.03472222222222222 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.003472222222222222 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.06944444444444444 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.02083333333333333 * fft_data[(i)+(j - 2) * data_size_rows] - 0.2083333333333333 * fft_data[(i)+(j + 1) * data_size_rows] + 0.06944444444444444 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.03472222222222222 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.02083333333333333 * fft_data[(i)+(j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 1) + (j - 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] - 0.03472222222222222 * fft_data[(i - 2) + (j - 1) * data_size_rows] - 0.06944444444444444 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.2083333333333333 * fft_data[(i)+(j - 1) * data_size_rows] - 0.06944444444444444 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(3, 1) = 0.003472222222222222 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.03472222222222222 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.03472222222222222 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.06944444444444444 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.06944444444444444 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.03472222222222222 * fft_data[(i + 2) + (j + 1) * data_size_rows] - 0.003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 1) + (j - 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.03472222222222222 * fft_data[(i - 2) + (j - 1) * data_size_rows] - 0.06944444444444444 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.06944444444444444 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(4, 1) = 0.006944444444444444 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.001736111111111111 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.01736111111111111 * fft_data[(i + 2) + (j - 1) * data_size_rows] + 0.01736111111111111 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.06944444444444444 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.01041666666666667 * fft_data[(i)+(j - 2) * data_size_rows] + 0.1041666666666667 * fft_data[(i)+(j + 1) * data_size_rows] - 0.06944444444444444 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.01736111111111111 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.001736111111111111 * fft_data[(i - 2) + (j + 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.01041666666666667 * fft_data[(i)+(j + 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.001736111111111111 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 1) + (j - 2) * data_size_rows] - 0.001736111111111111 * fft_data[(i + 2) + (j - 2) * data_size_rows] - 0.01736111111111111 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.06944444444444444 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.1041666666666667 * fft_data[(i)+(j - 1) * data_size_rows] + 0.06944444444444444 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(5, 1) = 0.0003472222222222222 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.001736111111111111 * fft_data[(i - 1) + (j - 2) * data_size_rows] + 0.01736111111111111 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.003472222222222222 * fft_data[(i + 3) + (j - 1) * data_size_rows] - 0.003472222222222222 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.01736111111111111 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.003472222222222222 * fft_data[(i)+(j - 2) * data_size_rows] - 0.03472222222222222 * fft_data[(i)+(j + 1) * data_size_rows] + 0.03472222222222222 * fft_data[(i + 1) + (j + 1) * data_size_rows] - 0.01736111111111111 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 3) + (j + 1) * data_size_rows] - 0.0003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.001736111111111111 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i)+(j + 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 1) + (j + 2) * data_size_rows] - 0.001736111111111111 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.0003472222222222222 * fft_data[(i + 3) + (j + 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.001736111111111111 * fft_data[(i + 2) + (j - 2) * data_size_rows] - 0.0003472222222222222 * fft_data[(i + 3) + (j - 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i - 2) + (j - 1) * data_size_rows] - 0.01736111111111111 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.03472222222222222 * fft_data[(i)+(j - 1) * data_size_rows] - 0.03472222222222222 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(0, 2) = 0.0006944444444444444 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.01805555555555556 * fft_data[(i - 1) + (j - 2) * data_size_rows] + 0.001388888888888889 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.004166666666666667 * fft_data[(i - 2) + (j)*data_size_rows] - 0.1083333333333333 * fft_data[(i - 1) + (j)*data_size_rows] - 0.275 * fft_data[(i)+(j)*data_size_rows] - 0.1083333333333333 * fft_data[(i + 1) + (j)*data_size_rows] - 0.004166666666666667 * fft_data[(i + 2) + (j)*data_size_rows] + 0.001388888888888889 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.03611111111111111 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.04583333333333333 * fft_data[(i)+(j - 2) * data_size_rows] + 0.09166666666666667 * fft_data[(i)+(j + 1) * data_size_rows] + 0.03611111111111111 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.001388888888888889 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.0006944444444444444 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.01805555555555556 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.04583333333333333 * fft_data[(i)+(j + 2) * data_size_rows] + 0.01805555555555556 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.0006944444444444444 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.01805555555555556 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.0006944444444444444 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.001388888888888889 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.03611111111111111 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.09166666666666667 * fft_data[(i)+(j - 1) * data_size_rows] + 0.03611111111111111 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(1, 2) = 0.006944444444444444 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.03472222222222222 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.02083333333333333 * fft_data[(i - 2) + (j)*data_size_rows] + 0.2083333333333333 * fft_data[(i - 1) + (j)*data_size_rows] - 0.2083333333333333 * fft_data[(i + 1) + (j)*data_size_rows] - 0.02083333333333333 * fft_data[(i + 2) + (j)*data_size_rows] - 0.006944444444444444 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.06944444444444444 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.06944444444444444 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 2) + (j + 1) * data_size_rows] - 0.003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] - 0.03472222222222222 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.03472222222222222 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.03472222222222222 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 2) + (j - 1) * data_size_rows] - 0.06944444444444444 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.06944444444444444 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(2, 2) = 0.006944444444444444 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i - 1) + (j - 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.04166666666666667 * fft_data[(i - 2) + (j)*data_size_rows] - 0.08333333333333333 * fft_data[(i - 1) + (j)*data_size_rows] + 0.25 * fft_data[(i)+(j)*data_size_rows] - 0.08333333333333333 * fft_data[(i + 1) + (j)*data_size_rows] - 0.04166666666666667 * fft_data[(i + 2) + (j)*data_size_rows] + 0.01388888888888889 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.04166666666666667 * fft_data[(i)+(j - 2) * data_size_rows] - 0.08333333333333333 * fft_data[(i)+(j + 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.01388888888888889 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.04166666666666667 * fft_data[(i)+(j + 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.08333333333333333 * fft_data[(i)+(j - 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(3, 2) = 0.01388888888888889 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i + 2) + (j - 1) * data_size_rows] + 0.04166666666666667 * fft_data[(i - 2) + (j)*data_size_rows] - 0.08333333333333333 * fft_data[(i - 1) + (j)*data_size_rows] + 0.08333333333333333 * fft_data[(i + 1) + (j)*data_size_rows] - 0.04166666666666667 * fft_data[(i + 2) + (j)*data_size_rows] - 0.01388888888888889 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.01388888888888889 * fft_data[(i + 2) + (j + 1) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 2) + (j + 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 2) + (j - 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(4, 2) = 0.003472222222222222 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i - 1) + (j - 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.02083333333333333 * fft_data[(i - 2) + (j)*data_size_rows] + 0.08333333333333333 * fft_data[(i - 1) + (j)*data_size_rows] - 0.125 * fft_data[(i)+(j)*data_size_rows] + 0.08333333333333333 * fft_data[(i + 1) + (j)*data_size_rows] - 0.02083333333333333 * fft_data[(i + 2) + (j)*data_size_rows] + 0.006944444444444444 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.02083333333333333 * fft_data[(i)+(j - 2) * data_size_rows] + 0.04166666666666667 * fft_data[(i)+(j + 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.02083333333333333 * fft_data[(i)+(j + 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 2) + (j - 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.04166666666666667 * fft_data[(i)+(j - 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(5, 2) = 0.003472222222222222 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.0006944444444444444 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 2) + (j - 1) * data_size_rows] + 0.001388888888888889 * fft_data[(i + 3) + (j - 1) * data_size_rows] + 0.004166666666666667 * fft_data[(i - 2) + (j)*data_size_rows] - 0.02083333333333333 * fft_data[(i - 1) + (j)*data_size_rows] + 0.04166666666666667 * fft_data[(i)+(j)*data_size_rows] - 0.04166666666666667 * fft_data[(i + 1) + (j)*data_size_rows] + 0.02083333333333333 * fft_data[(i + 2) + (j)*data_size_rows] - 0.004166666666666667 * fft_data[(i + 3) + (j)*data_size_rows] - 0.001388888888888889 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.006944444444444444 * fft_data[(i)+(j - 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i)+(j + 1) * data_size_rows] + 0.01388888888888889 * fft_data[(i + 1) + (j + 1) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.001388888888888889 * fft_data[(i + 3) + (j + 1) * data_size_rows] - 0.0006944444444444444 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i)+(j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 1) + (j + 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.0006944444444444444 * fft_data[(i + 3) + (j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 1) + (j - 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.0006944444444444444 * fft_data[(i + 3) + (j - 2) * data_size_rows] - 0.001388888888888889 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.01388888888888889 * fft_data[(i)+(j - 1) * data_size_rows] + 0.01388888888888889 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(0, 3) = 0.001388888888888889 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.01805555555555556 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.0006944444444444444 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.001388888888888889 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.03611111111111111 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.04583333333333333 * fft_data[(i)+(j - 2) * data_size_rows] - 0.09166666666666667 * fft_data[(i)+(j + 1) * data_size_rows] - 0.03611111111111111 * fft_data[(i + 1) + (j + 1) * data_size_rows] - 0.001388888888888889 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.0006944444444444444 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.01805555555555556 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.04583333333333333 * fft_data[(i)+(j + 2) * data_size_rows] + 0.01805555555555556 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.0006944444444444444 * fft_data[(i + 2) + (j + 2) * data_size_rows] - 0.01805555555555556 * fft_data[(i + 1) + (j - 2) * data_size_rows] - 0.0006944444444444444 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.001388888888888889 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.03611111111111111 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.09166666666666667 * fft_data[(i)+(j - 1) * data_size_rows] + 0.03611111111111111 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(1, 3) = 0.003472222222222222 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.03472222222222222 * fft_data[(i - 1) + (j - 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 2) + (j - 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.06944444444444444 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.06944444444444444 * fft_data[(i + 1) + (j + 1) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 2) + (j + 1) * data_size_rows] - 0.003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] - 0.03472222222222222 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.03472222222222222 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] - 0.03472222222222222 * fft_data[(i + 1) + (j - 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 2) + (j - 1) * data_size_rows] - 0.06944444444444444 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.06944444444444444 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(2, 3) = 0.01388888888888889 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.01388888888888889 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.04166666666666667 * fft_data[(i)+(j - 2) * data_size_rows] + 0.08333333333333333 * fft_data[(i)+(j + 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i + 1) + (j + 1) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.04166666666666667 * fft_data[(i)+(j + 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 2) + (j + 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 1) + (j - 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.08333333333333333 * fft_data[(i)+(j - 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(3, 3) = 0.006944444444444444 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i - 1) + (j - 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i + 2) + (j - 1) * data_size_rows] + 0.01388888888888889 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i + 1) + (j + 1) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 2) + (j + 1) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i + 1) + (j - 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 2) + (j - 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(4, 3) = 0.01388888888888889 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.02083333333333333 * fft_data[(i)+(j - 2) * data_size_rows] - 0.04166666666666667 * fft_data[(i)+(j + 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i + 1) + (j + 1) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.02083333333333333 * fft_data[(i)+(j + 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i + 1) + (j - 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 2) + (j - 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.04166666666666667 * fft_data[(i)+(j - 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(5, 3) = 0.0006944444444444444 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 2) + (j - 1) * data_size_rows] + 0.001388888888888889 * fft_data[(i + 3) + (j - 1) * data_size_rows] + 0.001388888888888889 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i)+(j - 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i)+(j + 1) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 2) + (j + 1) * data_size_rows] - 0.001388888888888889 * fft_data[(i + 3) + (j + 1) * data_size_rows] - 0.0006944444444444444 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i)+(j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 1) + (j + 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.0006944444444444444 * fft_data[(i + 3) + (j + 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] - 0.0006944444444444444 * fft_data[(i + 3) + (j - 2) * data_size_rows] - 0.001388888888888889 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.01388888888888889 * fft_data[(i)+(j - 1) * data_size_rows] + 0.01388888888888889 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(0, 4) = 0.0003472222222222222 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.009027777777777778 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.001388888888888889 * fft_data[(i + 2) + (j - 1) * data_size_rows] + 0.002083333333333333 * fft_data[(i - 2) + (j)*data_size_rows] + 0.05416666666666667 * fft_data[(i - 1) + (j)*data_size_rows] + 0.1375 * fft_data[(i)+(j)*data_size_rows] + 0.05416666666666667 * fft_data[(i + 1) + (j)*data_size_rows] + 0.002083333333333333 * fft_data[(i + 2) + (j)*data_size_rows] - 0.001388888888888889 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.03611111111111111 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.02291666666666667 * fft_data[(i)+(j - 2) * data_size_rows] - 0.09166666666666667 * fft_data[(i)+(j + 1) * data_size_rows] - 0.03611111111111111 * fft_data[(i + 1) + (j + 1) * data_size_rows] - 0.001388888888888889 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.0003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.009027777777777778 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.02291666666666667 * fft_data[(i)+(j + 2) * data_size_rows] + 0.009027777777777778 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.0003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.009027777777777778 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.0003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] - 0.001388888888888889 * fft_data[(i - 2) + (j - 1) * data_size_rows] - 0.03611111111111111 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.09166666666666667 * fft_data[(i)+(j - 1) * data_size_rows] - 0.03611111111111111 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(1, 4) = 0.1041666666666667 * fft_data[(i + 1) + (j)*data_size_rows] - 0.01736111111111111 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.01041666666666667 * fft_data[(i - 2) + (j)*data_size_rows] - 0.1041666666666667 * fft_data[(i - 1) + (j)*data_size_rows] - 0.001736111111111111 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.01041666666666667 * fft_data[(i + 2) + (j)*data_size_rows] + 0.006944444444444444 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.06944444444444444 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.06944444444444444 * fft_data[(i + 1) + (j + 1) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 2) + (j + 1) * data_size_rows] - 0.001736111111111111 * fft_data[(i - 2) + (j + 2) * data_size_rows] - 0.01736111111111111 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.01736111111111111 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.001736111111111111 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.01736111111111111 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.001736111111111111 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.06944444444444444 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.06944444444444444 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(2, 4) = 0.003472222222222222 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 2) + (j - 1) * data_size_rows] + 0.02083333333333333 * fft_data[(i - 2) + (j)*data_size_rows] + 0.04166666666666667 * fft_data[(i - 1) + (j)*data_size_rows] - 0.125 * fft_data[(i)+(j)*data_size_rows] + 0.04166666666666667 * fft_data[(i + 1) + (j)*data_size_rows] + 0.02083333333333333 * fft_data[(i + 2) + (j)*data_size_rows] - 0.01388888888888889 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.02083333333333333 * fft_data[(i)+(j - 2) * data_size_rows] + 0.08333333333333333 * fft_data[(i)+(j + 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i + 1) + (j + 1) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.02083333333333333 * fft_data[(i)+(j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i - 2) + (j - 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.08333333333333333 * fft_data[(i)+(j - 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(3, 4) = 0.006944444444444444 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.02083333333333333 * fft_data[(i - 2) + (j)*data_size_rows] + 0.04166666666666667 * fft_data[(i - 1) + (j)*data_size_rows] - 0.04166666666666667 * fft_data[(i + 1) + (j)*data_size_rows] + 0.02083333333333333 * fft_data[(i + 2) + (j)*data_size_rows] + 0.01388888888888889 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i + 1) + (j + 1) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 2) + (j + 1) * data_size_rows] - 0.003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i - 2) + (j - 1) * data_size_rows] - 0.02777777777777778 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(4, 4) = 0.001736111111111111 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 2) + (j - 1) * data_size_rows] + 0.01041666666666667 * fft_data[(i - 2) + (j)*data_size_rows] - 0.04166666666666667 * fft_data[(i - 1) + (j)*data_size_rows] + 0.0625 * fft_data[(i)+(j)*data_size_rows] - 0.04166666666666667 * fft_data[(i + 1) + (j)*data_size_rows] + 0.01041666666666667 * fft_data[(i + 2) + (j)*data_size_rows] - 0.006944444444444444 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.01041666666666667 * fft_data[(i)+(j - 2) * data_size_rows] - 0.04166666666666667 * fft_data[(i)+(j + 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i + 1) + (j + 1) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.001736111111111111 * fft_data[(i - 2) + (j + 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.01041666666666667 * fft_data[(i)+(j + 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.001736111111111111 * fft_data[(i + 2) + (j + 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.001736111111111111 * fft_data[(i + 2) + (j - 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.04166666666666667 * fft_data[(i)+(j - 1) * data_size_rows] + 0.02777777777777778 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(5, 4) = 0.001736111111111111 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.0003472222222222222 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.001388888888888889 * fft_data[(i + 3) + (j - 1) * data_size_rows] - 0.002083333333333333 * fft_data[(i - 2) + (j)*data_size_rows] + 0.01041666666666667 * fft_data[(i - 1) + (j)*data_size_rows] - 0.02083333333333333 * fft_data[(i)+(j)*data_size_rows] + 0.02083333333333333 * fft_data[(i + 1) + (j)*data_size_rows] - 0.01041666666666667 * fft_data[(i + 2) + (j)*data_size_rows] + 0.002083333333333333 * fft_data[(i + 3) + (j)*data_size_rows] + 0.001388888888888889 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.003472222222222222 * fft_data[(i)+(j - 2) * data_size_rows] + 0.01388888888888889 * fft_data[(i)+(j + 1) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 2) + (j + 1) * data_size_rows] - 0.001388888888888889 * fft_data[(i + 3) + (j + 1) * data_size_rows] - 0.0003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.001736111111111111 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i)+(j + 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 1) + (j + 2) * data_size_rows] - 0.001736111111111111 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.0003472222222222222 * fft_data[(i + 3) + (j + 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 1) + (j - 2) * data_size_rows] - 0.001736111111111111 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.0003472222222222222 * fft_data[(i + 3) + (j - 2) * data_size_rows] + 0.001388888888888889 * fft_data[(i - 2) + (j - 1) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.01388888888888889 * fft_data[(i)+(j - 1) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(0, 5) = 0.0003472222222222222 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.001805555555555556 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.00006944444444444444 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.0006944444444444444 * fft_data[(i - 2) + (j)*data_size_rows] - 0.01805555555555556 * fft_data[(i - 1) + (j)*data_size_rows] - 0.04583333333333333 * fft_data[(i)+(j)*data_size_rows] - 0.01805555555555556 * fft_data[(i + 1) + (j)*data_size_rows] - 0.0006944444444444444 * fft_data[(i + 2) + (j)*data_size_rows] + 0.0006944444444444444 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.01805555555555556 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.004583333333333333 * fft_data[(i)+(j - 2) * data_size_rows] + 0.04583333333333333 * fft_data[(i)+(j + 1) * data_size_rows] + 0.01805555555555556 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.0006944444444444444 * fft_data[(i + 2) + (j + 1) * data_size_rows] - 0.0003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] - 0.009027777777777778 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.02291666666666667 * fft_data[(i)+(j + 2) * data_size_rows] - 0.009027777777777778 * fft_data[(i + 1) + (j + 2) * data_size_rows] - 0.0003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] - 0.001805555555555556 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.00006944444444444444 * fft_data[(i - 2) + (j + 3) * data_size_rows] + 0.001805555555555556 * fft_data[(i - 1) + (j + 3) * data_size_rows] + 0.004583333333333333 * fft_data[(i)+(j + 3) * data_size_rows] + 0.001805555555555556 * fft_data[(i + 1) + (j + 3) * data_size_rows] + 0.00006944444444444444 * fft_data[(i + 2) + (j + 3) * data_size_rows] - 0.00006944444444444444 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.0003472222222222222 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.009027777777777778 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.02291666666666667 * fft_data[(i)+(j - 1) * data_size_rows] + 0.009027777777777778 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(1, 5) = 0.0003472222222222222 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i - 1) + (j - 2) * data_size_rows] + 0.001736111111111111 * fft_data[(i + 2) + (j - 1) * data_size_rows] + 0.003472222222222222 * fft_data[(i - 2) + (j)*data_size_rows] + 0.03472222222222222 * fft_data[(i - 1) + (j)*data_size_rows] - 0.03472222222222222 * fft_data[(i + 1) + (j)*data_size_rows] - 0.003472222222222222 * fft_data[(i + 2) + (j)*data_size_rows] - 0.003472222222222222 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.03472222222222222 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.03472222222222222 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.001736111111111111 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.01736111111111111 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.01736111111111111 * fft_data[(i + 1) + (j + 2) * data_size_rows] - 0.001736111111111111 * fft_data[(i + 2) + (j + 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i + 1) + (j - 2) * data_size_rows] - 0.0003472222222222222 * fft_data[(i - 2) + (j + 3) * data_size_rows] - 0.003472222222222222 * fft_data[(i - 1) + (j + 3) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 1) + (j + 3) * data_size_rows] + 0.0003472222222222222 * fft_data[(i + 2) + (j + 3) * data_size_rows] - 0.0003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] - 0.001736111111111111 * fft_data[(i - 2) + (j - 1) * data_size_rows] - 0.01736111111111111 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.01736111111111111 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(2, 5) = 0.003472222222222222 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.001388888888888889 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.0006944444444444444 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 2) + (j)*data_size_rows] - 0.01388888888888889 * fft_data[(i - 1) + (j)*data_size_rows] + 0.04166666666666667 * fft_data[(i)+(j)*data_size_rows] - 0.01388888888888889 * fft_data[(i + 1) + (j)*data_size_rows] - 0.006944444444444444 * fft_data[(i + 2) + (j)*data_size_rows] + 0.006944444444444444 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.01388888888888889 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.004166666666666667 * fft_data[(i)+(j - 2) * data_size_rows] - 0.04166666666666667 * fft_data[(i)+(j + 1) * data_size_rows] + 0.01388888888888889 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 2) + (j + 1) * data_size_rows] - 0.003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.02083333333333333 * fft_data[(i)+(j + 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 1) + (j + 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] - 0.001388888888888889 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.0006944444444444444 * fft_data[(i - 2) + (j + 3) * data_size_rows] + 0.001388888888888889 * fft_data[(i - 1) + (j + 3) * data_size_rows] - 0.004166666666666667 * fft_data[(i)+(j + 3) * data_size_rows] + 0.001388888888888889 * fft_data[(i + 1) + (j + 3) * data_size_rows] + 0.0006944444444444444 * fft_data[(i + 2) + (j + 3) * data_size_rows] - 0.0006944444444444444 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.02083333333333333 * fft_data[(i)+(j - 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(3, 5) = 0.0006944444444444444 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.001388888888888889 * fft_data[(i - 1) + (j - 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j - 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 2) + (j)*data_size_rows] - 0.01388888888888889 * fft_data[(i - 1) + (j)*data_size_rows] + 0.01388888888888889 * fft_data[(i + 1) + (j)*data_size_rows] - 0.006944444444444444 * fft_data[(i + 2) + (j)*data_size_rows] - 0.006944444444444444 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.01388888888888889 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 1) + (j + 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.001388888888888889 * fft_data[(i + 1) + (j - 2) * data_size_rows] - 0.0006944444444444444 * fft_data[(i - 2) + (j + 3) * data_size_rows] + 0.001388888888888889 * fft_data[(i - 1) + (j + 3) * data_size_rows] - 0.001388888888888889 * fft_data[(i + 1) + (j + 3) * data_size_rows] + 0.0006944444444444444 * fft_data[(i + 2) + (j + 3) * data_size_rows] - 0.0006944444444444444 * fft_data[(i + 2) + (j - 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(4, 5) = 0.001388888888888889 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.0003472222222222222 * fft_data[(i - 2) + (j - 2) * data_size_rows] + 0.001736111111111111 * fft_data[(i + 2) + (j - 1) * data_size_rows] - 0.003472222222222222 * fft_data[(i - 2) + (j)*data_size_rows] + 0.01388888888888889 * fft_data[(i - 1) + (j)*data_size_rows] - 0.02083333333333333 * fft_data[(i)+(j)*data_size_rows] + 0.01388888888888889 * fft_data[(i + 1) + (j)*data_size_rows] - 0.003472222222222222 * fft_data[(i + 2) + (j)*data_size_rows] + 0.003472222222222222 * fft_data[(i - 2) + (j + 1) * data_size_rows] - 0.01388888888888889 * fft_data[(i - 1) + (j + 1) * data_size_rows] - 0.002083333333333333 * fft_data[(i)+(j - 2) * data_size_rows] + 0.02083333333333333 * fft_data[(i)+(j + 1) * data_size_rows] - 0.01388888888888889 * fft_data[(i + 1) + (j + 1) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j + 1) * data_size_rows] - 0.001736111111111111 * fft_data[(i - 2) + (j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i - 1) + (j + 2) * data_size_rows] - 0.01041666666666667 * fft_data[(i)+(j + 2) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 1) + (j + 2) * data_size_rows] - 0.001736111111111111 * fft_data[(i + 2) + (j + 2) * data_size_rows] + 0.001388888888888889 * fft_data[(i + 1) + (j - 2) * data_size_rows] + 0.0003472222222222222 * fft_data[(i - 2) + (j + 3) * data_size_rows] - 0.001388888888888889 * fft_data[(i - 1) + (j + 3) * data_size_rows] + 0.002083333333333333 * fft_data[(i)+(j + 3) * data_size_rows] - 0.001388888888888889 * fft_data[(i + 1) + (j + 3) * data_size_rows] + 0.0003472222222222222 * fft_data[(i + 2) + (j + 3) * data_size_rows] - 0.0003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] + 0.001736111111111111 * fft_data[(i - 2) + (j - 1) * data_size_rows] - 0.006944444444444444 * fft_data[(i - 1) + (j - 1) * data_size_rows] + 0.01041666666666667 * fft_data[(i)+(j - 1) * data_size_rows] - 0.006944444444444444 * fft_data[(i + 1) + (j - 1) * data_size_rows];
					bicvar_mat->eg_mat[i][j].InterpCoef_mat(5, 5) = 0.00006944444444444444 * fft_data[(i - 2) + (j - 2) * data_size_rows] - 0.0003472222222222222 * fft_data[(i - 1) + (j - 2) * data_size_rows] - 0.001736111111111111 * fft_data[(i + 2) + (j - 1) * data_size_rows] + 0.0003472222222222222 * fft_data[(i + 3) + (j - 1) * data_size_rows] + 0.0006944444444444444 * fft_data[(i - 2) + (j)*data_size_rows] - 0.003472222222222222 * fft_data[(i - 1) + (j)*data_size_rows] + 0.006944444444444444 * fft_data[(i)+(j)*data_size_rows] - 0.006944444444444444 * fft_data[(i + 1) + (j)*data_size_rows] + 0.003472222222222222 * fft_data[(i + 2) + (j)*data_size_rows] - 0.0006944444444444444 * fft_data[(i + 3) + (j)*data_size_rows] - 0.0006944444444444444 * fft_data[(i - 2) + (j + 1) * data_size_rows] + 0.003472222222222222 * fft_data[(i - 1) + (j + 1) * data_size_rows] + 0.0006944444444444444 * fft_data[(i)+(j - 2) * data_size_rows] - 0.006944444444444444 * fft_data[(i)+(j + 1) * data_size_rows] + 0.006944444444444444 * fft_data[(i + 1) + (j + 1) * data_size_rows] - 0.003472222222222222 * fft_data[(i + 2) + (j + 1) * data_size_rows] + 0.0006944444444444444 * fft_data[(i + 3) + (j + 1) * data_size_rows] + 0.0003472222222222222 * fft_data[(i - 2) + (j + 2) * data_size_rows] - 0.001736111111111111 * fft_data[(i - 1) + (j + 2) * data_size_rows] + 0.003472222222222222 * fft_data[(i)+(j + 2) * data_size_rows] - 0.003472222222222222 * fft_data[(i + 1) + (j + 2) * data_size_rows] + 0.001736111111111111 * fft_data[(i + 2) + (j + 2) * data_size_rows] - 0.0003472222222222222 * fft_data[(i + 3) + (j + 2) * data_size_rows] - 0.0006944444444444444 * fft_data[(i + 1) + (j - 2) * data_size_rows] - 0.00006944444444444444 * fft_data[(i - 2) + (j + 3) * data_size_rows] + 0.0003472222222222222 * fft_data[(i - 1) + (j + 3) * data_size_rows] - 0.0006944444444444444 * fft_data[(i)+(j + 3) * data_size_rows] + 0.0006944444444444444 * fft_data[(i + 1) + (j + 3) * data_size_rows] - 0.0003472222222222222 * fft_data[(i + 2) + (j + 3) * data_size_rows] + 0.00006944444444444444 * fft_data[(i + 3) + (j + 3) * data_size_rows] + 0.0003472222222222222 * fft_data[(i + 2) + (j - 2) * data_size_rows] - 0.00006944444444444444 * fft_data[(i + 3) + (j - 2) * data_size_rows] - 0.0003472222222222222 * fft_data[(i - 2) + (j - 1) * data_size_rows] + 0.001736111111111111 * fft_data[(i - 1) + (j - 1) * data_size_rows] - 0.003472222222222222 * fft_data[(i)+(j - 1) * data_size_rows] + 0.003472222222222222 * fft_data[(i + 1) + (j - 1) * data_size_rows];

					bicvar_mat->eg_mat[i][j].valid = true;
				}
			}

			delete[] fft_data;
		}
			break;
		}
	}

	void Image2D_double::get_hess(Eigen::MatrixXd* value_mat, Image2D_InterpCoef_double* bic_var, Image2D_Mask_double* mask, int window_R, int Step_Length, Window_Cross_type cross, Interpolation_method interp, Image2D_Hess_double* hess)
	{
		for (int ii = 0; ii < value_mat->rows(); ++ii)
		{
			for (int jj = 0; jj < value_mat->cols(); ++jj)
			{
				hess->at_hess(ii,jj).valid = false;
			}
		}

		double Num_weight = 0;
		int duak_R = window_R * window_R;
		Eigen::MatrixXd Cross_matrix = Eigen::MatrixXd::Zero(window_R * 2 + 1, window_R * 2 + 1);
		for (int pp = - window_R; pp < window_R + 1; ++pp)
		{
			for (int qq = - window_R; qq <  window_R + 1; ++qq)
			{
				if (cross == Window_Cross_type::Circle_type)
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
				if (cross == Window_Cross_type::Square_type)
				{
					Cross_matrix(pp + window_R, qq + window_R) = 1;
					Num_weight += 1.0;
				}
			}
		}


#pragma omp parallel for
		for (int ii = window_R; ii < (value_mat->rows() - window_R); ++ii)
		{
			for (int jj = window_R; jj < (value_mat->cols() - window_R); ++jj)
			{
				get_hess_pixel(value_mat, ii, jj, bic_var, mask, window_R, Step_Length, Cross_matrix, Num_weight, hess);
			}
		}
	}
	void Image2D_double::get_hess_pixel(Eigen::MatrixXd* value_mat, int pixel_x, int pixel_y, Image2D_InterpCoef_double* bic_var, Image2D_Mask_double* mask, int window_R, int Step_Length, Eigen::MatrixXd Cross_matrix, int Num_weight, Image2D_Hess_double* hess)
	{
		int ii = pixel_x;
		int jj = pixel_y;

		if (ii % Step_Length != 0)
		{
			return;
		}
		if (jj % Step_Length != 0)
		{
			return;
		}
		if (!mask->eg_mat(ii, jj))
		{
			return;
		}
		double mean_value = 0;

		for (int pp = ii - window_R; pp < ii + window_R + 1; ++pp)
		{
			for (int qq = jj - window_R; qq < jj + window_R + 1; ++qq)
			{
				if (Cross_matrix(pp + window_R - ii, qq + window_R - jj))
				{
					mean_value += (*value_mat)(pp, qq);
				}
			}
		}
		mean_value /= Num_weight;
		hess->at_hess(ii, jj).mean_val = mean_value;
		double dev_val = 0;
		for (int pp = ii - window_R; pp < ii + window_R + 1; ++pp)
		{
			for (int qq = jj - window_R; qq < jj + window_R + 1; ++qq)
			{
				if (Cross_matrix(pp + window_R - ii, qq + window_R - jj))
				{
					dev_val += pow((*value_mat)(pp, qq) - mean_value, 2);
				}

			}
		}
		if (dev_val == 0)
		{
			hess->at_hess(ii, jj).dev_val = NAN;
			return;
		}
		dev_val = 1.0 / sqrt(dev_val);
		hess->at_hess(ii, jj).dev_val = dev_val;

		double delta_x, delta_y;
		hess->at_hess(ii, jj).Hess_mat = Matrix6d::Zero(6, 6);
		double dv, du, dvp1, dup1, dvp2, dup2;
		for (int pp = ii - window_R; pp < ii + window_R + 1; ++pp)
		{
			for (int qq = jj - window_R; qq < jj + window_R + 1; ++qq)
			{
				if (Cross_matrix(pp + window_R - ii, qq + window_R - jj))
				{
					delta_x = pp - ii;
					delta_y = qq - jj;
					dv = bic_var->eg_mat[pp][qq].InterpCoef_mat(1, 0);
					du = bic_var->eg_mat[pp][qq].InterpCoef_mat(0, 1);
					dvp1 = dv * delta_x;
					dvp2 = dv * delta_y;
					dup1 = du * delta_x;
					dup2 = du * delta_y;
					hess->at_hess(ii, jj).Hess_mat(0, 0) += dv * dv;
					hess->at_hess(ii, jj).Hess_mat(1, 0) += dv * du;
					hess->at_hess(ii,jj).Hess_mat(2, 0) += dv * dvp1;
					hess->at_hess(ii,jj).Hess_mat(3, 0) += dv * dvp2;
					hess->at_hess(ii,jj).Hess_mat(4, 0) += dv * dup1;
					hess->at_hess(ii,jj).Hess_mat(5, 0) += dv * dup2;

					hess->at_hess(ii,jj).Hess_mat(1, 1) += du * du;
					hess->at_hess(ii,jj).Hess_mat(2, 1) += du * dvp1;
					hess->at_hess(ii,jj).Hess_mat(3, 1) += du * dvp2;
					hess->at_hess(ii,jj).Hess_mat(4, 1) += du * dup1;
					hess->at_hess(ii,jj).Hess_mat(5, 1) += du * dup2;

					hess->at_hess(ii,jj).Hess_mat(2, 2) += dvp1 * dvp1;
					hess->at_hess(ii,jj).Hess_mat(3, 2) += dvp1 * dvp2;
					hess->at_hess(ii,jj).Hess_mat(4, 2) += dvp1 * dup1;
					hess->at_hess(ii,jj).Hess_mat(5, 2) += dvp1 * dup2;

					hess->at_hess(ii,jj).Hess_mat(3, 3) += dvp2 * dvp2;
					hess->at_hess(ii,jj).Hess_mat(4, 3) += dvp2 * dup1;
					hess->at_hess(ii,jj).Hess_mat(5, 3) += dvp2 * dup2;

					hess->at_hess(ii,jj).Hess_mat(4, 4) += dup1 * dup1;
					hess->at_hess(ii,jj).Hess_mat(5, 4) += dup1 * dup2;

					hess->at_hess(ii,jj).Hess_mat(5, 5) += dup2 * dup2;
				}
			}
		}
		for (int pp = 0; pp < 6; ++pp)
		{
			for (int qq = 0; qq <= pp; ++qq)
			{
				hess->at_hess(ii,jj).Hess_mat(pp, qq) = hess->at_hess(ii,jj).Hess_mat(pp, qq) * 2.0 * dev_val * dev_val;
			}
		}
		for (int pp = 0; pp < 6; ++pp)
		{
			for (int qq = 0; qq < pp; ++qq)
			{
				hess->at_hess(ii,jj).Hess_mat(qq, pp) = hess->at_hess(ii,jj).Hess_mat(pp, qq);
			}
		}
		hess->at_hess(ii,jj).Hess_mat_inv = hess->at_hess(ii, jj).Hess_mat.inverse();
		hess->at_hess(ii,jj).valid = true;
	}
	void Image2D_double::get_hess2(Eigen::MatrixXd* value_mat, Image2D_InterpCoef_double* bic_var, Image2D_Mask_double* mask, int window_R, int Step_Length, Window_Cross_type cross, Interpolation_method interp, Image2D_Hess_double* hess)
	{
		for (int ii = 0; ii < value_mat->rows(); ++ii)
		{
			for (int jj = 0; jj < value_mat->cols(); ++jj)
			{
				hess->at_hess2(ii, jj).valid = false;
			}
		}

		double Num_weight = 0;
		int duak_R = window_R * window_R;
		Eigen::MatrixXd Cross_matrix = Eigen::MatrixXd::Zero(window_R * 2 + 1, window_R * 2 + 1);
		for (int pp = -window_R; pp < window_R + 1; ++pp)
		{
			for (int qq = -window_R; qq < window_R + 1; ++qq)
			{
				if (cross == Window_Cross_type::Circle_type)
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
				if (cross == Window_Cross_type::Square_type)
				{
					Cross_matrix(pp + window_R, qq + window_R) = 1;
					Num_weight += 1.0;
				}
			}
		}


#pragma omp parallel for
		for (int ii = window_R; ii < (value_mat->rows() - window_R); ++ii)
		{
			for (int jj = window_R; jj < (value_mat->cols() - window_R); ++jj)
			{
				get_hess_pixel2(value_mat, ii, jj, bic_var, mask, window_R, Step_Length, Cross_matrix, Num_weight, hess);
			}
		}
	}
	void Image2D_double::get_hess_pixel2(Eigen::MatrixXd* value_mat, int pixel_x, int pixel_y, Image2D_InterpCoef_double* bic_var, Image2D_Mask_double* mask, int window_R, int Step_Length, Eigen::MatrixXd Cross_matrix, int Num_weight, Image2D_Hess_double* hess)
	{
		int ii = pixel_x;
		int jj = pixel_y;

		if (ii % Step_Length != 0)
		{
			return;
		}
		if (jj % Step_Length != 0)
		{
			return;
		}
		if (!mask->eg_mat(ii, jj))
		{
			return;
		}
		double mean_value = 0;

		for (int pp = ii - window_R; pp < ii + window_R + 1; ++pp)
		{
			for (int qq = jj - window_R; qq < jj + window_R + 1; ++qq)
			{
				if (Cross_matrix(pp + window_R - ii, qq + window_R - jj))
				{
					mean_value += (*value_mat)(pp, qq);
				}
			}
		}
		mean_value /= Num_weight;
		hess->at_hess2(ii, jj).mean_val = mean_value;
		double dev_val = 0;
		for (int pp = ii - window_R; pp < ii + window_R + 1; ++pp)
		{
			for (int qq = jj - window_R; qq < jj + window_R + 1; ++qq)
			{
				if (Cross_matrix(pp + window_R - ii, qq + window_R - jj))
				{
					dev_val += pow((*value_mat)(pp, qq) - mean_value, 2);
				}

			}
		}
		if (dev_val == 0)
		{
			hess->at_hess2(ii, jj).dev_val = NAN;
			return;
		}
		dev_val = 1.0 / sqrt(dev_val);
		hess->at_hess2(ii, jj).dev_val = dev_val;

		double delta_x, delta_y;
		hess->at_hess2(ii, jj).Hess_mat = Matrix12d::Zero(12, 12);
		double dv, du, dvp1, dup1, dvp2, dup2;
		double dvp3, dup3, dvp4, dup4;
		double dvp5, dup5, dvp6, dup6;
		for (int pp = ii - window_R; pp < ii + window_R + 1; ++pp)
		{
			for (int qq = jj - window_R; qq < jj + window_R + 1; ++qq)
			{
				if (Cross_matrix(pp + window_R - ii, qq + window_R - jj))
				{
					delta_x = pp - ii;
					delta_y = qq - jj;
					dv = bic_var->eg_mat[pp][qq].InterpCoef_mat(1, 0);
					du = bic_var->eg_mat[pp][qq].InterpCoef_mat(0, 1);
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

					hess->at_hess2(ii, jj).Hess_mat(0, 0) += dv * dv;
					hess->at_hess2(ii, jj).Hess_mat(1, 0) += dv * du;
					hess->at_hess2(ii, jj).Hess_mat(2, 0) += dv * dvp1;
					hess->at_hess2(ii, jj).Hess_mat(3, 0) += dv * dvp2;
					hess->at_hess2(ii, jj).Hess_mat(4, 0) += dv * dvp3;
					hess->at_hess2(ii, jj).Hess_mat(5, 0) += dv * dvp4;
					hess->at_hess2(ii, jj).Hess_mat(6, 0) += dv * dvp5;
					hess->at_hess2(ii, jj).Hess_mat(7, 0) += dv * dup1;
					hess->at_hess2(ii, jj).Hess_mat(8, 0) += dv * dup2;
					hess->at_hess2(ii, jj).Hess_mat(9, 0) += dv * dup3;
					hess->at_hess2(ii, jj).Hess_mat(10, 0) += dv * dup4;
					hess->at_hess2(ii, jj).Hess_mat(11, 0) += dv * dup5;

					hess->at_hess2(ii, jj).Hess_mat(1, 1) += du * du;
					hess->at_hess2(ii, jj).Hess_mat(2, 1) += du * dvp1;
					hess->at_hess2(ii, jj).Hess_mat(3, 1) += du * dvp2;
					hess->at_hess2(ii, jj).Hess_mat(4, 1) += du * dvp3;
					hess->at_hess2(ii, jj).Hess_mat(5, 1) += du * dvp4;
					hess->at_hess2(ii, jj).Hess_mat(6, 1) += du * dvp5;
					hess->at_hess2(ii, jj).Hess_mat(7, 1) += du * dup1;
					hess->at_hess2(ii, jj).Hess_mat(8, 1) += du * dup2;
					hess->at_hess2(ii, jj).Hess_mat(9, 1) += du * dup3;
					hess->at_hess2(ii, jj).Hess_mat(10, 1) += du * dup4;
					hess->at_hess2(ii, jj).Hess_mat(11, 1) += du * dup5;

					hess->at_hess2(ii, jj).Hess_mat(2, 2) += dvp1 * dvp1;
					hess->at_hess2(ii, jj).Hess_mat(3, 2) += dvp1 * dvp2;
					hess->at_hess2(ii, jj).Hess_mat(4, 2) += dvp1 * dvp3;
					hess->at_hess2(ii, jj).Hess_mat(5, 2) += dvp1 * dvp4;
					hess->at_hess2(ii, jj).Hess_mat(6, 2) += dvp1 * dvp5;
					hess->at_hess2(ii, jj).Hess_mat(7, 2) += dvp1 * dup1;
					hess->at_hess2(ii, jj).Hess_mat(8, 2) += dvp1 * dup2;
					hess->at_hess2(ii, jj).Hess_mat(9, 2) += dvp1 * dup3;
					hess->at_hess2(ii, jj).Hess_mat(10, 2) += dvp1 * dup4;
					hess->at_hess2(ii, jj).Hess_mat(11, 2) += dvp1 * dup5;

					hess->at_hess2(ii, jj).Hess_mat(3, 3) += dvp2 * dvp2;
					hess->at_hess2(ii, jj).Hess_mat(4, 3) += dvp2 * dvp3;
					hess->at_hess2(ii, jj).Hess_mat(5, 3) += dvp2 * dvp4;
					hess->at_hess2(ii, jj).Hess_mat(6, 3) += dvp2 * dvp5;
					hess->at_hess2(ii, jj).Hess_mat(7, 3) += dvp2 * dup1;
					hess->at_hess2(ii, jj).Hess_mat(8, 3) += dvp2 * dup2;
					hess->at_hess2(ii, jj).Hess_mat(9, 3) += dvp2 * dup3;
					hess->at_hess2(ii, jj).Hess_mat(10, 3) += dvp2 * dup4;
					hess->at_hess2(ii, jj).Hess_mat(11, 3) += dvp2 * dup5;

					hess->at_hess2(ii, jj).Hess_mat(4, 4) += dvp3 * dvp3;
					hess->at_hess2(ii, jj).Hess_mat(5, 4) += dvp3 * dvp4;
					hess->at_hess2(ii, jj).Hess_mat(6, 4) += dvp3 * dvp5;
					hess->at_hess2(ii, jj).Hess_mat(7, 4) += dvp3 * dup1;
					hess->at_hess2(ii, jj).Hess_mat(8, 4) += dvp3 * dup2;
					hess->at_hess2(ii, jj).Hess_mat(9, 4) += dvp3 * dup3;
					hess->at_hess2(ii, jj).Hess_mat(10, 4) += dvp3 * dup4;
					hess->at_hess2(ii, jj).Hess_mat(11, 4) += dvp3 * dup5;

					hess->at_hess2(ii, jj).Hess_mat(5, 5) += dvp4 * dvp4;
					hess->at_hess2(ii, jj).Hess_mat(6, 5) += dvp4 * dvp5;
					hess->at_hess2(ii, jj).Hess_mat(7, 5) += dvp4 * dup1;
					hess->at_hess2(ii, jj).Hess_mat(8, 5) += dvp4 * dup2;
					hess->at_hess2(ii, jj).Hess_mat(9, 5) += dvp4 * dup3;
					hess->at_hess2(ii, jj).Hess_mat(10, 5) += dvp4 * dup4;
					hess->at_hess2(ii, jj).Hess_mat(11, 5) += dvp4 * dup5;

					hess->at_hess2(ii, jj).Hess_mat(6, 6) += dvp5 * dvp5;
					hess->at_hess2(ii, jj).Hess_mat(7, 6) += dvp5 * dup1;
					hess->at_hess2(ii, jj).Hess_mat(8, 6) += dvp5 * dup2;
					hess->at_hess2(ii, jj).Hess_mat(9, 6) += dvp5 * dup3;
					hess->at_hess2(ii, jj).Hess_mat(10, 6) += dvp5 * dup4;
					hess->at_hess2(ii, jj).Hess_mat(11, 6) += dvp5 * dup5;

					hess->at_hess2(ii, jj).Hess_mat(7, 7) += dup1 * dup1;
					hess->at_hess2(ii, jj).Hess_mat(8, 7) += dup1 * dup2;
					hess->at_hess2(ii, jj).Hess_mat(9, 7) += dup1 * dup3;
					hess->at_hess2(ii, jj).Hess_mat(10, 7) += dup1 * dup4;
					hess->at_hess2(ii, jj).Hess_mat(11, 7) += dup1 * dup5;

					hess->at_hess2(ii, jj).Hess_mat(8, 8) += dup2 * dup2;
					hess->at_hess2(ii, jj).Hess_mat(9, 8) += dup2 * dup3;
					hess->at_hess2(ii, jj).Hess_mat(10, 8) += dup2 * dup4;
					hess->at_hess2(ii, jj).Hess_mat(11, 8) += dup2 * dup5;

					hess->at_hess2(ii, jj).Hess_mat(9, 9) += dup3 * dup3;
					hess->at_hess2(ii, jj).Hess_mat(10, 9) += dup3 * dup4;
					hess->at_hess2(ii, jj).Hess_mat(11, 9) += dup3 * dup5;

					hess->at_hess2(ii, jj).Hess_mat(10, 10) += dup4 * dup4;
					hess->at_hess2(ii, jj).Hess_mat(11, 10) += dup4 * dup5;

					hess->at_hess2(ii, jj).Hess_mat(11, 11) += dup5 * dup5;
				}
			}
		}
		for (int pp = 0; pp < 12; ++pp)
		{
			for (int qq = 0; qq <= pp; ++qq)
			{
				hess->at_hess2(ii, jj).Hess_mat(pp, qq) = hess->at_hess2(ii, jj).Hess_mat(pp, qq) * 2.0 * dev_val * dev_val;
			}
		}
		for (int pp = 0; pp < 12; ++pp)
		{
			for (int qq = 0; qq < pp; ++qq)
			{
				hess->at_hess2(ii, jj).Hess_mat(qq, pp) = hess->at_hess2(ii, jj).Hess_mat(pp, qq);
			}
		}
		hess->at_hess2(ii, jj).Hess_mat_inv = hess->at_hess2(ii, jj).Hess_mat.inverse();
		hess->at_hess2(ii, jj).valid = true;
	}

	void Image2D_double::get_bicvar_gpu(Eigen::MatrixXd* value_mat, Interpolation_method interp, Image2D_InterpCoef_double* bicvar_mat)
	{
		int data_size_rows = value_mat->rows();
		int data_size_cols = value_mat->cols();
		Get_Bicvar_gpu_double(value_mat->data(), bicvar_mat->eg_mat[0], value_mat->cols(), value_mat->rows(), interp);
	}

	void Image2D_double::get_hess_gpu(Eigen::MatrixXd* value_mat, Image2D_InterpCoef_double* bic_var, Image2D_Mask_double* mask, int window_R, int Step_Length, Image2D_Hess_double* hess)
	{
	}


	void Image2D_double::get_hess_and_bicvar_gpu(Eigen::MatrixXd* value_mat, Image2D_Mask_double* mask, int window_R, int Step_Length, Window_Cross_type cross, Interpolation_method interp, Image2D_Hess_double* hess, Image2D_InterpCoef_double* bicvar_mat)
	{
		int data_size_rows = value_mat->rows();
		int data_size_cols = value_mat->cols();
		Get_Hess_and_Bicvar_gpu_double(value_mat->data(), mask->eg_mat.data()
			, hess->get_hess_ptr(), bicvar_mat->eg_mat[0], value_mat->cols(), value_mat->rows(), window_R, Step_Length, cross, interp);

	}

	void Image2D_double::get_statistic_gpu(Eigen::MatrixXd* value_mat, int window_R, Image2D_Mean_double* mean_mat, Window_Cross_type cross)
	{
		int data_size_rows = value_mat->rows();
		int data_size_cols = value_mat->cols();
		Get_Mean_double(value_mat->data(), mean_mat->eg_mat[0], data_size_cols, data_size_rows, window_R, 1, cross);
	}
	double Image2D_double::kahanSum_double(std::vector<double> nums)
	{
		double sum = 0.0f;
		double c = 0.0f;
		for (auto num : nums) {
			double y = num - c;
			double t = sum + y;
			c = (t - sum) - y;
			sum = t;
		}
		return sum;
	}
}
