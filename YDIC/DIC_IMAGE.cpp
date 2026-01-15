#include "DIC_IMAGE.h"
#include <QString>
#include <QFileInfo>
#include <QFile>
#include <QDir>
namespace DIC
{
	//Result2D mat
	Image2D_Result::Image2D_Result()
	{
		pool_index_eg = 0;
		mem_index_eg = 0;
		pool_index_bf = 0;
		mem_index_bf = 0;
	}
	Image2D_Result::Image2D_Result(int width, int height)
	{
		pool_mat = nullptr;
		unsigned short* ptr1d_p = (unsigned short*)calloc(width * height
			, sizeof(unsigned short));
		pool_mat = (unsigned short**)malloc(height * sizeof(unsigned short*));
		for (int i = 0; i < height; i++)
		{
			pool_mat[i] = ptr1d_p + i * width;
		}
		mem_mat = nullptr;
		unsigned short* ptr1d_m = (unsigned short*)calloc(width * height
			, sizeof(unsigned short));
		mem_mat = (unsigned short**)malloc(height * sizeof(unsigned short*));
		for (int i = 0; i < height; i++)
		{
			mem_mat[i] = ptr1d_m + i * width;
		}
		pm_mat = nullptr;
		bool* ptr1d_pm = (bool*)calloc(width * height
			, sizeof(bool));
		pm_mat = (bool**)malloc(height * sizeof(bool*));
		for (int i = 0; i < height; i++)
		{
			pm_mat[i] = ptr1d_pm + i * width;
			for (int j = 0; j < width; j++)
			{
				pm_mat[i][j] = false;
			}
		}


		pool_mat_bf = nullptr;
		unsigned short* ptr1d_pb = (unsigned short*)calloc(width * height
			, sizeof(unsigned short));
		pool_mat_bf = (unsigned short**)malloc(height * sizeof(unsigned short*));
		for (int i = 0; i < height; i++)
		{
			pool_mat_bf[i] = ptr1d_pb + i * width;
		}
		mem_mat_bf = nullptr;
		unsigned short* ptr1d_mb = (unsigned short*)calloc(width * height
			, sizeof(unsigned short));
		mem_mat_bf = (unsigned short**)malloc(height * sizeof(unsigned short*));
		for (int i = 0; i < height; i++)
		{
			mem_mat_bf[i] = ptr1d_mb + i * width;
		}
		pm_mat_bf = nullptr;
		bool* ptr1d_pmb = (bool*)calloc(width * height
			, sizeof(bool));
		pm_mat_bf = (bool**)malloc(height * sizeof(bool*));
		for (int i = 0; i < height; i++)
		{
			pm_mat_bf[i] = ptr1d_pmb + i * width;
			for (int j = 0; j < width; j++)
			{
				pm_mat_bf[i][j] = false;
			}
		}
		pool_index_eg = 0;
		mem_index_eg = 0;
		pool_index_bf = 0;
		mem_index_bf = 0;
		this->width = width;
		this->height = height;
	}
	void Image2D_Result::set(int width, int height)
	{
		Delete2D_Result();
		pool_mat = nullptr;
		unsigned short* ptr1d_p = (unsigned short*)calloc(width * height
			, sizeof(unsigned short));
		pool_mat = (unsigned short**)malloc(height * sizeof(unsigned short*));
		for (int i = 0; i < height; i++)
		{
			pool_mat[i] = ptr1d_p + i * width;
		}
		mem_mat = nullptr;
		unsigned short* ptr1d_m = (unsigned short*)calloc(width * height
			, sizeof(unsigned short));
		mem_mat = (unsigned short**)malloc(height * sizeof(unsigned short*));
		for (int i = 0; i < height; i++)
		{
			mem_mat[i] = ptr1d_m + i * width;
		}
		pm_mat = nullptr;
		bool* ptr1d_pm = (bool*)calloc(width * height
			, sizeof(bool));
		pm_mat = (bool**)malloc(height * sizeof(bool*));
		for (int i = 0; i < height; i++)
		{
			pm_mat[i] = ptr1d_pm + i * width;
			for (int j = 0; j < width; j++)
			{
				pm_mat[i][j] = false;
			}
		}


		pool_mat_bf = nullptr;
		unsigned short* ptr1d_pb = (unsigned short*)calloc(width * height
			, sizeof(unsigned short));
		pool_mat_bf = (unsigned short**)malloc(height * sizeof(unsigned short*));
		for (int i = 0; i < height; i++)
		{
			pool_mat_bf[i] = ptr1d_pb + i * width;
		}
		mem_mat_bf = nullptr;
		unsigned short* ptr1d_mb = (unsigned short*)calloc(width * height
			, sizeof(unsigned short));
		mem_mat_bf = (unsigned short**)malloc(height * sizeof(unsigned short*));
		for (int i = 0; i < height; i++)
		{
			mem_mat_bf[i] = ptr1d_mb + i * width;
		}
		pm_mat_bf = nullptr;
		bool* ptr1d_pmb = (bool*)calloc(width * height
			, sizeof(bool));
		pm_mat_bf = (bool**)malloc(height * sizeof(bool*));
		for (int i = 0; i < height; i++)
		{
			pm_mat_bf[i] = ptr1d_pmb + i * width;
			for (int j = 0; j < width; j++)
			{
				pm_mat_bf[i][j] = false;
			}
		}
		pool_index_eg = 0;
		mem_index_eg = 0;
		pool_index_bf = 0;
		mem_index_bf = 0;
		this->width = width;
		this->height = height;
	}
	float Image2D_Result::check_valid(int x, int y, int mode, double th)
	{
		if (pm_mat == nullptr || pool_mat == nullptr || mem_mat == nullptr)
			return NAN;
		if (x >= height || x < 0 || y >= width || y < 0)
			return NAN;
		if (!pm_mat[x][y] || pool_mat[x][y] >= eg_mat_pool.size() || mem_mat[x][y] >= Mem_Pool_Size)
			return NAN;
		auto& temp = eg_mat_pool[pool_mat[x][y]][mem_mat[x][y]];
		if (!temp.valid)
			return NAN;
		if (!temp.valid_e && (mode==5|| mode == 6||mode == 7 || mode == 8 || mode == 9))
			return NAN;
		else
		{
			switch (mode)
			{
			case 0:
				return temp.Cur_pixel.y;
				break;
			case 1:
				return temp.Cur_pixel.x;
				break;
			case 2:
				return temp.Displace_pixel.y;
				break;
			case 3:
				return temp.Displace_pixel.x;
				break;
			case 4:
				return sqrt(temp.Displace_pixel.y * temp.Displace_pixel.y 
					+ temp.Displace_pixel.x * temp.Displace_pixel.x);
				break;
			case 5:
				if (temp.error_e < th)
				{
					return temp.Eyy;
				}
				else
				{
					return NAN;
				}
				break;
			case 6:
				if (temp.error_e < th)
				{
					return temp.Exx;
				}
				else
				{
					return NAN;
				}
				break;
			case 7:
				if (temp.error_e < th)
				{
					return temp.Exy;
				}
				else
				{
					return NAN;
				}
				break;
			case 8:
				if (temp.error_e < th)
				{
					return temp.E1;
				}
				else
				{
					return NAN;
				}
				break;
			case 9:
				if (temp.error_e < th)
				{
					return temp.E2;
				}
				else
				{
					return NAN;
				}
				break;
			case 10:
				return temp.NCC;
				break;
			case 11:
				return temp.iter;
				break;
			default:
				return NAN;
				break;
			}
		}

	}
	bool Image2D_Result::at_result_valid(int pp, int qq)
	{
		return pm_mat[pp][qq];
	}
	bool Image2D_Result::at_result_before_valid(int pp, int qq)
	{
		return pm_mat_bf[pp][qq];
	}
	void Image2D_Result::alloc_mem_result_and_before_vec(const std::vector<PointIEx>& points)
	{
		const size_t count = points.size();
		if (count == 0) return;

		auto ceil_div = [](size_t a, size_t b) { return (a + b - 1) / b; };
		const size_t blocks_needed = std::max<size_t>(1, ceil_div(count, Mem_Pool_Size));

		// 1) pool 预扩容（假定之前为空）
		eg_mat_pool.resize(blocks_needed, nullptr);
		before_mat_pool.resize(blocks_needed, nullptr);

		// 2) 更细颗粒：把 eg/before 两类块分配揉成一个并行循环
		tbb::parallel_for<size_t>(0, blocks_needed * 2, [&](size_t i) {
			const size_t b = i / 2;
			if ((i & 1) == 0) {
				eg_mat_pool[b] = new DIC_Result_2D_struct[Mem_Pool_Size];
			}
			else {
				before_mat_pool[b] = new DIC_Result_before_function_struct[Mem_Pool_Size];
			}
			});

		// 3) 并行写索引（无共享计数器，纯算式定位）
		tbb::parallel_for<size_t>(0, count, [&](size_t i) {
			const PointIEx& pt = points[i];

			const int pool_idx = static_cast<int>(i / Mem_Pool_Size);
			const int mem_idx = static_cast<int>(i % Mem_Pool_Size);

			// eg
			pool_mat[pt.x][pt.y] = pool_idx;
			mem_mat[pt.x][pt.y] = mem_idx;
			pm_mat[pt.x][pt.y] = true;

			// before
			pool_mat_bf[pt.x][pt.y] = pool_idx;
			mem_mat_bf[pt.x][pt.y] = mem_idx;
			pm_mat_bf[pt.x][pt.y] = true;
			});

		// 4) 推进游标（下次插入位置）
		pool_index_eg = count / Mem_Pool_Size;
		mem_index_eg = count % Mem_Pool_Size;
		pool_index_bf = pool_index_eg;
		mem_index_bf = mem_index_eg;
	}
	DIC_Result_2D_struct& Image2D_Result::at_result(int pp, int qq)
	{
		return eg_mat_pool[pool_mat[pp][qq]][mem_mat[pp][qq]];
	}
	DIC_Result_before_function_struct& Image2D_Result::at_result_befero(int pp, int qq)
	{
		return before_mat_pool[pool_mat_bf[pp][qq]][mem_mat_bf[pp][qq]];
	}
	Image2D_Result::Image2D_Result(const Image2D_Result& other)
	{
		Delete2D_Result();

		interval = other.interval;
		interval_N = other.interval_N;
		width = other.width;
		height = other.height;
		pool_index_eg = other.pool_index_eg;
		mem_index_eg = other.mem_index_eg;
		pool_index_bf = other.pool_index_bf;
		mem_index_bf = other.mem_index_bf;
		valid_points = other.valid_points;
		eg_mat_pool.resize(other.eg_mat_pool.size());
		before_mat_pool.resize(other.before_mat_pool.size());

		tbb::parallel_invoke(
			// 任务 1：拷贝 eg_mat_pool
			[&] {
				tbb::parallel_for(size_t(0), other.eg_mat_pool.size(), [&](size_t ii) {
					DIC_Result_2D_struct* pool_piece = new DIC_Result_2D_struct[Mem_Pool_Size];
					memcpy(pool_piece, other.eg_mat_pool[ii], Mem_Pool_Size * sizeof(DIC_Result_2D_struct));
					eg_mat_pool[ii] = pool_piece;
					});
			},

			// 任务 2：拷贝 before_mat_pool
			[&] {
				tbb::parallel_for(size_t(0), other.before_mat_pool.size(), [&](size_t ii) {
					DIC_Result_before_function_struct* before_pool_piece = new DIC_Result_before_function_struct[Mem_Pool_Size];
					memcpy(before_pool_piece, other.before_mat_pool[ii], Mem_Pool_Size * sizeof(DIC_Result_before_function_struct));
					before_mat_pool[ii] = before_pool_piece;
					});
			},

			// 任务 3：拷贝 pool_mat
			[&] {
				if (other.pool_mat != nullptr) {
					pool_mat = nullptr;
					unsigned short* ptr1d_p = (unsigned short*)calloc(width * height, sizeof(unsigned short));
					memcpy(ptr1d_p, other.pool_mat[0], width * height * sizeof(unsigned short));
					pool_mat = (unsigned short**)malloc(height * sizeof(unsigned short*));
					tbb::parallel_for(0, height, [&](int i) {
						pool_mat[i] = ptr1d_p + i * width;
						});
				}
			},

			// 任务 4：拷贝 mem_mat
			[&] {
				if (other.mem_mat != nullptr) {
					mem_mat = nullptr;
					unsigned short* ptr1d_m = (unsigned short*)calloc(width * height, sizeof(unsigned short));
					memcpy(ptr1d_m, other.mem_mat[0], width * height * sizeof(unsigned short));
					mem_mat = (unsigned short**)malloc(height * sizeof(unsigned short*));
					tbb::parallel_for(0, height, [&](int i) {
						mem_mat[i] = ptr1d_m + i * width;
						});
				}
			},

			// 任务 5：拷贝 pm_mat（bool 类型）
			[&] {
				if (other.pm_mat != nullptr) {
					pm_mat = nullptr;
					bool* ptr1d_pm = (bool*)calloc(width * height, sizeof(bool));
					memcpy(ptr1d_pm, other.pm_mat[0], width * height * sizeof(bool));
					pm_mat = (bool**)malloc(height * sizeof(bool*));
					tbb::parallel_for(0, height, [&](int i) {
						pm_mat[i] = ptr1d_pm + i * width;
						});
				}
			}
		);
	}
	Image2D_Result& Image2D_Result::operator=(const Image2D_Result& other)
	{
		if (this == &other)
			return *this;

		// 释放旧的资源
		Delete2D_Result();

		interval = other.interval;
		interval_N = other.interval_N;
		width = other.width;
		height = other.height;
		pool_index_eg = other.pool_index_eg;
		mem_index_eg = other.mem_index_eg;
		pool_index_bf = other.pool_index_bf;
		mem_index_bf = other.mem_index_bf;
		valid_points = other.valid_points;
		eg_mat_pool.resize(other.eg_mat_pool.size());
		before_mat_pool.resize(other.before_mat_pool.size());

		tbb::parallel_invoke(
			// 任务 1：拷贝 eg_mat_pool
			[&] {
				tbb::parallel_for(size_t(0), other.eg_mat_pool.size(), [&](size_t ii) {
					DIC_Result_2D_struct* pool_piece = new DIC_Result_2D_struct[Mem_Pool_Size];
					memcpy(pool_piece, other.eg_mat_pool[ii], Mem_Pool_Size * sizeof(DIC_Result_2D_struct));
					eg_mat_pool[ii] = pool_piece;
					});
			},

			// 任务 2：拷贝 before_mat_pool
			[&] {
				tbb::parallel_for(size_t(0), other.before_mat_pool.size(), [&](size_t ii) {
					DIC_Result_before_function_struct* before_pool_piece = new DIC_Result_before_function_struct[Mem_Pool_Size];
					memcpy(before_pool_piece, other.before_mat_pool[ii], Mem_Pool_Size * sizeof(DIC_Result_before_function_struct));
					before_mat_pool[ii] = before_pool_piece;
					});
			},

			// 任务 3：拷贝 pool_mat
			[&] {
				if (other.pool_mat != nullptr) {
					pool_mat = nullptr;
					unsigned short* ptr1d_p = (unsigned short*)calloc(width * height, sizeof(unsigned short));
					memcpy(ptr1d_p, other.pool_mat[0], width * height * sizeof(unsigned short));
					pool_mat = (unsigned short**)malloc(height * sizeof(unsigned short*));
					tbb::parallel_for(0, height, [&](int i) {
						pool_mat[i] = ptr1d_p + i * width;
						});
				}
			},

			// 任务 4：拷贝 mem_mat
			[&] {
				if (other.mem_mat != nullptr) {
					mem_mat = nullptr;
					unsigned short* ptr1d_m = (unsigned short*)calloc(width * height, sizeof(unsigned short));
					memcpy(ptr1d_m, other.mem_mat[0], width * height * sizeof(unsigned short));
					mem_mat = (unsigned short**)malloc(height * sizeof(unsigned short*));
					tbb::parallel_for(0, height, [&](int i) {
						mem_mat[i] = ptr1d_m + i * width;
						});
				}
			},

			// 任务 5：拷贝 pm_mat（bool 类型）
			[&] {
				if (other.pm_mat != nullptr) {
					pm_mat = nullptr;
					bool* ptr1d_pm = (bool*)calloc(width * height, sizeof(bool));
					memcpy(ptr1d_pm, other.pm_mat[0], width * height * sizeof(bool));
					pm_mat = (bool**)malloc(height * sizeof(bool*));
					tbb::parallel_for(0, height, [&](int i) {
						pm_mat[i] = ptr1d_pm + i * width;
						});
				}
			},

			// 任务 6：拷贝 pool_mat_bf
			[&] {
				if (other.pool_mat_bf != nullptr) {
					pool_mat_bf = nullptr;
					unsigned short* ptr1d_pb = (unsigned short*)calloc(width * height, sizeof(unsigned short));
					memcpy(ptr1d_pb, other.pool_mat_bf[0], width * height * sizeof(unsigned short));
					pool_mat_bf = (unsigned short**)malloc(height * sizeof(unsigned short*));
					tbb::parallel_for(0, height, [&](int i) {
						pool_mat_bf[i] = ptr1d_pb + i * width;
						});
				}
			},

			// 任务 7：拷贝 mem_mat_bf
			[&] {
				if (other.mem_mat_bf != nullptr) {
					mem_mat_bf = nullptr;
					unsigned short* ptr1d_mb = (unsigned short*)calloc(width * height, sizeof(unsigned short));
					memcpy(ptr1d_mb, other.mem_mat_bf[0], width * height * sizeof(unsigned short));
					mem_mat_bf = (unsigned short**)malloc(height * sizeof(unsigned short*));
					tbb::parallel_for(0, height, [&](int i) {
						mem_mat_bf[i] = ptr1d_mb + i * width;
						});
				}
			},

			// 任务 8：拷贝 pm_mat_bf（bool 类型）
			[&] {
				if (other.pm_mat_bf != nullptr) {
					pm_mat_bf = nullptr;
					bool* ptr1d_pmb = (bool*)calloc(width * height, sizeof(bool));
					memcpy(ptr1d_pmb, other.pm_mat_bf[0], width * height * sizeof(bool));
					pm_mat_bf = (bool**)malloc(height * sizeof(bool*));
					tbb::parallel_for(0, height, [&](int i) {
						pm_mat_bf[i] = ptr1d_pmb + i * width;
						});
				}
			}
		);
		return *this;
	}
	void Image2D_Result::quick_copy(const Image2D_Result& other)
	{
		interval = other.interval;
		interval_N = other.interval_N;
		width = other.width;
		height = other.height;
		pool_index_eg = other.pool_index_eg;
		mem_index_eg = other.mem_index_eg;
		pool_index_bf = other.pool_index_bf;
		mem_index_bf = other.mem_index_bf;
		valid_points = other.valid_points;

		tbb::parallel_invoke(
			[&] {
				tbb::parallel_for(size_t(0), other.eg_mat_pool.size(), [&](size_t ii) {
					memcpy(eg_mat_pool[ii], other.eg_mat_pool[ii], Mem_Pool_Size * sizeof(DIC_Result_2D_struct));
					});
			},
			[&] {
				tbb::parallel_for(size_t(0), other.before_mat_pool.size(), [&](size_t ii) {
					memcpy(before_mat_pool[ii], other.before_mat_pool[ii], Mem_Pool_Size * sizeof(DIC_Result_before_function_struct));
					});
			},
			[&] {
				if (other.pool_mat != nullptr) {
					memcpy(pool_mat[0], other.pool_mat[0], width * height * sizeof(unsigned short));
				}
			},
			[&] {
				if (other.mem_mat != nullptr) {
					memcpy(mem_mat[0], other.mem_mat[0], width * height * sizeof(unsigned short));
				}
			},
			[&] {
				if (other.pm_mat != nullptr) {
					memcpy(pm_mat[0], other.pm_mat[0], width * height * sizeof(bool));
				}
			},
			[&] {
				if (other.pool_mat_bf != nullptr) {
					memcpy(pool_mat_bf[0], other.pool_mat_bf[0], width * height * sizeof(unsigned short));
				}
			},
			[&] {
				if (other.mem_mat_bf != nullptr) {
					memcpy(mem_mat_bf[0], other.mem_mat_bf[0], width * height * sizeof(unsigned short));
				}
			},
			[&] {
				if (other.pm_mat_bf != nullptr) {
					memcpy(pm_mat_bf[0], other.pm_mat_bf[0], width * height * sizeof(bool));
				}
			}
		);
	}
	void Image2D_Result::Delete2D_Result()
	{
		if (pm_mat_bf != nullptr)
		{
			free(pm_mat_bf[0]);
			free(pm_mat_bf);
			pm_mat_bf = nullptr;
		}
		if (pool_mat_bf != nullptr)
		{
			free(pool_mat_bf[0]);
			free(pool_mat_bf);
			pool_mat_bf = nullptr;
		}
		if (mem_mat_bf != nullptr)
		{
			free(mem_mat_bf[0]);
			free(mem_mat_bf);
			mem_mat_bf = nullptr;
		}
		if (pm_mat != nullptr)
		{
			free(pm_mat[0]);
			free(pm_mat);
			pm_mat = nullptr;
		}
		if (pool_mat != nullptr)
		{
			free(pool_mat[0]);
			free(pool_mat);
			pool_mat = nullptr;
		}
		if (mem_mat != nullptr)
		{
			free(mem_mat[0]);
			free(mem_mat);
			mem_mat = nullptr;
		}
		for (int i = 0; i < eg_mat_pool.size(); ++i)
		{
			delete[] eg_mat_pool[i];
			eg_mat_pool[i] = nullptr;
		}
		eg_mat_pool.clear();
		for (int i = 0; i < before_mat_pool.size(); ++i)
		{
			delete[] before_mat_pool[i];
			before_mat_pool[i] = nullptr;
		}
		before_mat_pool.clear();
	}
	Image2D_Result::~Image2D_Result()
	{
		Delete2D_Result();
	}

	//Result3D mat
	Image3D_Result::Image3D_Result()
	{
		pool_index_eg = 0;
		mem_index_eg = 0;
		pool_index_bf = 0;
		mem_index_bf = 0;
	}
	Image3D_Result::Image3D_Result(int width, int height)
	{
		pool_mat = nullptr;
		unsigned short* ptr1d_p = (unsigned short*)calloc(width * height
			, sizeof(unsigned short));
		pool_mat = (unsigned short**)malloc(height * sizeof(unsigned short*));
		for (int i = 0; i < height; i++)
		{
			pool_mat[i] = ptr1d_p + i * width;
		}
		mem_mat = nullptr;
		unsigned short* ptr1d_m = (unsigned short*)calloc(width * height
			, sizeof(unsigned short));
		mem_mat = (unsigned short**)malloc(height * sizeof(unsigned short*));
		for (int i = 0; i < height; i++)
		{
			mem_mat[i] = ptr1d_m + i * width;
		}
		pm_mat = nullptr;
		bool* ptr1d_pm = (bool*)calloc(width * height
			, sizeof(bool));
		pm_mat = (bool**)malloc(height * sizeof(bool*));
		for (int i = 0; i < height; i++)
		{
			pm_mat[i] = ptr1d_pm + i * width;
			for (int j = 0; j < width; j++)
			{
				pm_mat[i][j] = false;
			}
		}


		pool_mat_bf = nullptr;
		unsigned short* ptr1d_pb = (unsigned short*)calloc(width * height
			, sizeof(unsigned short));
		pool_mat_bf = (unsigned short**)malloc(height * sizeof(unsigned short*));
		for (int i = 0; i < height; i++)
		{
			pool_mat_bf[i] = ptr1d_pb + i * width;
		}
		mem_mat_bf = nullptr;
		unsigned short* ptr1d_mb = (unsigned short*)calloc(width * height
			, sizeof(unsigned short));
		mem_mat_bf = (unsigned short**)malloc(height * sizeof(unsigned short*));
		for (int i = 0; i < height; i++)
		{
			mem_mat_bf[i] = ptr1d_mb + i * width;
		}
		pm_mat_bf = nullptr;
		bool* ptr1d_pmb = (bool*)calloc(width * height
			, sizeof(bool));
		pm_mat_bf = (bool**)malloc(height * sizeof(bool*));
		for (int i = 0; i < height; i++)
		{
			pm_mat_bf[i] = ptr1d_pmb + i * width;
			for (int j = 0; j < width; j++)
			{
				pm_mat_bf[i][j] = false;
			}
		}
		pool_index_eg = 0;
		mem_index_eg = 0;
		pool_index_bf = 0;
		mem_index_bf = 0;
		this->width = width;
		this->height = height;
	}
	void Image3D_Result::set(int width, int height)
	{
		Delete3D_Result();
		pool_mat = nullptr;
		unsigned short* ptr1d_p = (unsigned short*)calloc(width * height
			, sizeof(unsigned short));
		pool_mat = (unsigned short**)malloc(height * sizeof(unsigned short*));
		for (int i = 0; i < height; i++)
		{
			pool_mat[i] = ptr1d_p + i * width;
		}
		mem_mat = nullptr;
		unsigned short* ptr1d_m = (unsigned short*)calloc(width * height
			, sizeof(unsigned short));
		mem_mat = (unsigned short**)malloc(height * sizeof(unsigned short*));
		for (int i = 0; i < height; i++)
		{
			mem_mat[i] = ptr1d_m + i * width;
		}
		pm_mat = nullptr;
		bool* ptr1d_pm = (bool*)calloc(width * height
			, sizeof(bool));
		pm_mat = (bool**)malloc(height * sizeof(bool*));
		for (int i = 0; i < height; i++)
		{
			pm_mat[i] = ptr1d_pm + i * width;
			for (int j = 0; j < width; j++)
			{
				pm_mat[i][j] = false;
			}
		}


		pool_mat_bf = nullptr;
		unsigned short* ptr1d_pb = (unsigned short*)calloc(width * height
			, sizeof(unsigned short));
		pool_mat_bf = (unsigned short**)malloc(height * sizeof(unsigned short*));
		for (int i = 0; i < height; i++)
		{
			pool_mat_bf[i] = ptr1d_pb + i * width;
		}
		mem_mat_bf = nullptr;
		unsigned short* ptr1d_mb = (unsigned short*)calloc(width * height
			, sizeof(unsigned short));
		mem_mat_bf = (unsigned short**)malloc(height * sizeof(unsigned short*));
		for (int i = 0; i < height; i++)
		{
			mem_mat_bf[i] = ptr1d_mb + i * width;
		}
		pm_mat_bf = nullptr;
		bool* ptr1d_pmb = (bool*)calloc(width * height
			, sizeof(bool));
		pm_mat_bf = (bool**)malloc(height * sizeof(bool*));
		for (int i = 0; i < height; i++)
		{
			pm_mat_bf[i] = ptr1d_pmb + i * width;
			for (int j = 0; j < width; j++)
			{
				pm_mat_bf[i][j] = false;
			}
		}
		pool_index_eg = 0;
		mem_index_eg = 0;
		pool_index_bf = 0;
		mem_index_bf = 0;
		this->width = width;
		this->height = height;
	}
	bool Image3D_Result::at_result_valid(int pp, int qq)
	{
		return pm_mat[pp][qq];
	}
	bool Image3D_Result::at_result_before_valid(int pp, int qq)
	{
		return pm_mat_bf[pp][qq];
	}
	void Image3D_Result::alloc_mem_result_and_before_vec(const std::vector<PointIEx>& points)
	{
		const size_t count = points.size();
		if (count == 0) return;


		auto ceil_div = [](size_t a, size_t b) -> size_t { return (a + b - 1) / b; };
		const size_t blocks_needed = std::max<size_t>(1, ceil_div(count, Mem_Pool_Size));

		// 1) 预扩容到目标块数（两个 pool 均为空 → 直接 resize）
		eg_mat_pool.resize(blocks_needed, nullptr);
		before_mat_pool.resize(blocks_needed, nullptr);

		// 2) 更细颗粒度的并行块分配：
		//    两条“类型流水线”并行执行，每条内部再对各块并行 new
		tbb::parallel_invoke(
			[&] {
				tbb::parallel_for<size_t>(0, blocks_needed, [&](size_t b) {
					eg_mat_pool[b] = new DIC_Result_3D_struct[Mem_Pool_Size];
					});
			},
			[&] {
				tbb::parallel_for<size_t>(0, blocks_needed, [&](size_t b) {
					before_mat_pool[b] = new DIC_Result_before_function_struct_3D[Mem_Pool_Size];
					});
			}
		);

		// 3) 并行写入索引映射（无共享计数器；i 的映射是纯函数）
		tbb::parallel_for<size_t>(0, count, [&](size_t i) {
			const PointIEx& pt = points[i];

			// eg 索引
			const int pool_eg = static_cast<int>(i / Mem_Pool_Size);
			const int mem_eg = static_cast<int>(i % Mem_Pool_Size);

			pool_mat[pt.x][pt.y] = pool_eg;
			mem_mat[pt.x][pt.y] = mem_eg;
			pm_mat[pt.x][pt.y] = true;

			// before 索引（与 eg 同步推进）
			const int pool_bf = pool_eg;
			const int mem_bf = mem_eg;

			pool_mat_bf[pt.x][pt.y] = pool_bf;
			mem_mat_bf[pt.x][pt.y] = mem_bf;
			pm_mat_bf[pt.x][pt.y] = true;
			});

		// 4) 推进游标（下次插入位置）
		pool_index_eg = count / Mem_Pool_Size;
		mem_index_eg = count % Mem_Pool_Size;
		pool_index_bf = pool_index_eg;
		mem_index_bf = mem_index_eg;
	}
	DIC_Result_3D_struct& Image3D_Result::at_result(int pp, int qq)
	{
		return eg_mat_pool[pool_mat[pp][qq]][mem_mat[pp][qq]];
	}
	DIC_Result_before_function_struct_3D& Image3D_Result::at_result_befero(int pp, int qq)
	{
		return before_mat_pool[pool_mat_bf[pp][qq]][mem_mat_bf[pp][qq]];
	}
	float Image3D_Result::check_valid(int x, int y, int mode, double th)
	{
		if (pm_mat == nullptr || pool_mat == nullptr || mem_mat == nullptr)
			return NAN;
		if (x >= height || x < 0 || y >= width || y < 0)
			return NAN;
		if (!pm_mat[x][y] || pool_mat[x][y] >= eg_mat_pool.size() || mem_mat[x][y] >= Mem_Pool_Size)
			return NAN;
		auto& temp = eg_mat_pool[pool_mat[x][y]][mem_mat[x][y]];
		if (!temp.valid)
			return NAN;
		if (!temp.valid_d && (mode == 3 || mode == 4 || mode == 5 || mode == 6))
			return NAN;
		else if (!temp.valid_e && (mode == 7 || mode == 8 || mode == 9 || mode == 10 || mode == 11 ))
			return NAN;
		else
		{
			switch (mode)
			{
			case 0:
				return temp.Cur_xyz.x;
				break;
			case 1:
				return temp.Cur_xyz.y;
				break;
			case 2:
				return temp.Cur_xyz.z;
				break;
			case 3:
				return temp.Displace_xyz.x;
				break;
			case 4:
				return temp.Displace_xyz.y;
				break;
			case 5:
				return temp.Displace_xyz.z;
				break;
			case 6:
				return sqrt(temp.Displace_xyz.y * temp.Displace_xyz.y +
					temp.Displace_xyz.x * temp.Displace_xyz.x +
					temp.Displace_xyz.z * temp.Displace_xyz.z);
				break;
			case 7:
				if (temp.error_e < th)
				{
					return temp.Exx;
				}
				else
				{
					return NAN;
				}
				break;
			case 8:
				if (temp.error_e < th)
				{
					return temp.Eyy;
				}
				else
				{
					return NAN;
				}
				break;
			case 9:
				if (temp.error_e < th)
				{
					return temp.Exy;
				}
				else
				{
					return NAN;
				}
				break;
			case 10:
				if (temp.error_e < th)
				{
					return temp.E1;
				}
				else
				{
					return NAN;
				}
				break;
			case 11:
				if (temp.error_e < th)
				{
					return temp.E2;
				}
				else
				{
					return NAN;
				}
				break;
			case 12:
				return temp.NCC_2d;
				break;
			case 13:
				return temp.NCC_3d;
				break;
			case 14:
				return temp.Iter_2d;
				break;
			case 15:
				return temp.Iter_3d;
				break;
			default:
				return NAN;
				break;
			}
		}

		return NAN;
	}
	float Image3D_Result::check_valid_view(int x, int y, int view, int mode)
	{
		if (pm_mat == nullptr || pool_mat == nullptr || mem_mat == nullptr)
			return NAN;
		if (x >= height || x < 0 || y >= width || y < 0)
			return NAN;
		if (!pm_mat[x][y] || pool_mat[x][y] >= eg_mat_pool.size() || mem_mat[x][y] >= Mem_Pool_Size)
			return NAN;
		auto& temp = eg_mat_pool[pool_mat[x][y]][mem_mat[x][y]];
		if (!temp.valid)
			return NAN;
		if (!temp.View[view].valid)
		{
			return NAN;
		}
		auto& temp2 = eg_mat_pool[pool_mat[x][y]][mem_mat[x][y]].View[view];

		switch (mode)
		{
		case 0:
			return temp2.Cur_pixel.y;
			break;
		case 1:
			return temp2.Cur_pixel.x;
			break;
		default:
			return NAN;
			break;
		}
	}
	Image3D_Result::Image3D_Result(const Image3D_Result& other)
	{
		// 释放旧的资源
		Delete3D_Result();

		interval = other.interval;
		interval_N = other.interval_N;
		width = other.width;
		height = other.height;
		pool_index_eg = other.pool_index_eg;
		mem_index_eg = other.mem_index_eg;
		pool_index_bf = other.pool_index_bf;
		mem_index_bf = other.mem_index_bf;
		valid_points = other.valid_points;
		eg_mat_pool.resize(other.eg_mat_pool.size());
		before_mat_pool.resize(other.before_mat_pool.size());

		tbb::parallel_invoke(
			// 任务 1：拷贝 eg_mat_pool
			[&] {
				tbb::parallel_for(size_t(0), other.eg_mat_pool.size(), [&](size_t ii) {
					DIC_Result_3D_struct* pool_piece = new DIC_Result_3D_struct[Mem_Pool_Size];
					memcpy(pool_piece, other.eg_mat_pool[ii], Mem_Pool_Size * sizeof(DIC_Result_3D_struct));
					eg_mat_pool[ii] = pool_piece;
					});
			},

			// 任务 2：拷贝 before_mat_pool
			[&] {
				tbb::parallel_for(size_t(0), other.before_mat_pool.size(), [&](size_t ii) {
					DIC_Result_before_function_struct_3D* before_pool_piece = new DIC_Result_before_function_struct_3D[Mem_Pool_Size];
					memcpy(before_pool_piece, other.before_mat_pool[ii], Mem_Pool_Size * sizeof(DIC_Result_before_function_struct_3D));
					before_mat_pool[ii] = before_pool_piece;
					});
			},

			// 任务 3：拷贝 pool_mat
			[&] {
				if (other.pool_mat != nullptr) {
					pool_mat = nullptr;
					unsigned short* ptr1d_p = (unsigned short*)calloc(width * height, sizeof(unsigned short));
					memcpy(ptr1d_p, other.pool_mat[0], width * height * sizeof(unsigned short));
					pool_mat = (unsigned short**)malloc(height * sizeof(unsigned short*));
					tbb::parallel_for(0, height, [&](int i) {
						pool_mat[i] = ptr1d_p + i * width;
						});
				}
			},

			// 任务 4：拷贝 mem_mat
			[&] {
				if (other.mem_mat != nullptr) {
					mem_mat = nullptr;
					unsigned short* ptr1d_m = (unsigned short*)calloc(width * height, sizeof(unsigned short));
					memcpy(ptr1d_m, other.mem_mat[0], width * height * sizeof(unsigned short));
					mem_mat = (unsigned short**)malloc(height * sizeof(unsigned short*));
					tbb::parallel_for(0, height, [&](int i) {
						mem_mat[i] = ptr1d_m + i * width;
						});
				}
			},

			// 任务 5：拷贝 pm_mat（bool 类型）
			[&] {
				if (other.pm_mat != nullptr) {
					pm_mat = nullptr;
					bool* ptr1d_pm = (bool*)calloc(width * height, sizeof(bool));
					memcpy(ptr1d_pm, other.pm_mat[0], width * height * sizeof(bool));
					pm_mat = (bool**)malloc(height * sizeof(bool*));
					tbb::parallel_for(0, height, [&](int i) {
						pm_mat[i] = ptr1d_pm + i * width;
						});
				}
			}
		);
	}
	Image3D_Result& Image3D_Result::operator=(const Image3D_Result& other)
	{
		if (this == &other)
			return *this;

		// 释放旧的资源
		Delete3D_Result();
		interval = other.interval;
		interval_N = other.interval_N;
		width = other.width;
		height = other.height;
		pool_index_eg = other.pool_index_eg;
		mem_index_eg = other.mem_index_eg;
		pool_index_bf = other.pool_index_bf;
		mem_index_bf = other.mem_index_bf;
		valid_points = other.valid_points;
		eg_mat_pool.resize(other.eg_mat_pool.size());
		before_mat_pool.resize(other.before_mat_pool.size()); 
		
		tbb::parallel_invoke(
			// 任务 1：拷贝 eg_mat_pool
			[&] {
				tbb::parallel_for(size_t(0), other.eg_mat_pool.size(), [&](size_t ii) {
					DIC_Result_3D_struct* pool_piece = new DIC_Result_3D_struct[Mem_Pool_Size];
					memcpy(pool_piece, other.eg_mat_pool[ii], Mem_Pool_Size * sizeof(DIC_Result_3D_struct));
					eg_mat_pool[ii] = pool_piece;
					});
			},

			// 任务 2：拷贝 before_mat_pool
			[&] {
				tbb::parallel_for(size_t(0), other.before_mat_pool.size(), [&](size_t ii) {
					DIC_Result_before_function_struct_3D* before_pool_piece = new DIC_Result_before_function_struct_3D[Mem_Pool_Size];
					memcpy(before_pool_piece, other.before_mat_pool[ii], Mem_Pool_Size * sizeof(DIC_Result_before_function_struct_3D));
					before_mat_pool[ii] = before_pool_piece;
					});
			},

			// 任务 3：拷贝 pool_mat
			[&] {
				if (other.pool_mat != nullptr) {
					pool_mat = nullptr;
					unsigned short* ptr1d_p = (unsigned short*)calloc(width * height, sizeof(unsigned short));
					memcpy(ptr1d_p, other.pool_mat[0], width * height * sizeof(unsigned short));
					pool_mat = (unsigned short**)malloc(height * sizeof(unsigned short*));
					tbb::parallel_for(0, height, [&](int i) {
						pool_mat[i] = ptr1d_p + i * width;
						});
				}
			},

			// 任务 4：拷贝 mem_mat
			[&] {
				if (other.mem_mat != nullptr) {
					mem_mat = nullptr;
					unsigned short* ptr1d_m = (unsigned short*)calloc(width * height, sizeof(unsigned short));
					memcpy(ptr1d_m, other.mem_mat[0], width * height * sizeof(unsigned short));
					mem_mat = (unsigned short**)malloc(height * sizeof(unsigned short*));
					tbb::parallel_for(0, height, [&](int i) {
						mem_mat[i] = ptr1d_m + i * width;
						});
				}
			},

			// 任务 5：拷贝 pm_mat（bool 类型）
			[&] {
				if (other.pm_mat != nullptr) {
					pm_mat = nullptr;
					bool* ptr1d_pm = (bool*)calloc(width * height, sizeof(bool));
					memcpy(ptr1d_pm, other.pm_mat[0], width * height * sizeof(bool));
					pm_mat = (bool**)malloc(height * sizeof(bool*));
					tbb::parallel_for(0, height, [&](int i) {
						pm_mat[i] = ptr1d_pm + i * width;
						});
				}
			},

			// 任务 6：拷贝 pool_mat_bf
			[&] {
				if (other.pool_mat_bf != nullptr) {
					pool_mat_bf = nullptr;
					unsigned short* ptr1d_pb = (unsigned short*)calloc(width * height, sizeof(unsigned short));
					memcpy(ptr1d_pb, other.pool_mat_bf[0], width * height * sizeof(unsigned short));
					pool_mat_bf = (unsigned short**)malloc(height * sizeof(unsigned short*));
					tbb::parallel_for(0, height, [&](int i) {
						pool_mat_bf[i] = ptr1d_pb + i * width;
						});
				}
			},

			// 任务 7：拷贝 mem_mat_bf
			[&] {
				if (other.mem_mat_bf != nullptr) {
					mem_mat_bf = nullptr;
					unsigned short* ptr1d_mb = (unsigned short*)calloc(width * height, sizeof(unsigned short));
					memcpy(ptr1d_mb, other.mem_mat_bf[0], width * height * sizeof(unsigned short));
					mem_mat_bf = (unsigned short**)malloc(height * sizeof(unsigned short*));
					tbb::parallel_for(0, height, [&](int i) {
						mem_mat_bf[i] = ptr1d_mb + i * width;
						});
				}
			},

			// 任务 8：拷贝 pm_mat_bf（bool 类型）
			[&] {
				if (other.pm_mat_bf != nullptr) {
					pm_mat_bf = nullptr;
					bool* ptr1d_pmb = (bool*)calloc(width * height, sizeof(bool));
					memcpy(ptr1d_pmb, other.pm_mat_bf[0], width * height * sizeof(bool));
					pm_mat_bf = (bool**)malloc(height * sizeof(bool*));
					tbb::parallel_for(0, height, [&](int i) {
						pm_mat_bf[i] = ptr1d_pmb + i * width;
						});
				}
			}
		);
		return *this;
	}
	void Image3D_Result::quick_copy(const Image3D_Result& other)
	{
		interval = other.interval;
		interval_N = other.interval_N;
		width = other.width;
		height = other.height;
		pool_index_eg = other.pool_index_eg;
		mem_index_eg = other.mem_index_eg;
		pool_index_bf = other.pool_index_bf;
		mem_index_bf = other.mem_index_bf;
		valid_points = other.valid_points;

		tbb::parallel_invoke(
			[&] {
				tbb::parallel_for(size_t(0), other.eg_mat_pool.size(), [&](size_t ii) {
					memcpy(eg_mat_pool[ii], other.eg_mat_pool[ii], Mem_Pool_Size * sizeof(DIC_Result_3D_struct));
					});
			},
			[&] {
				tbb::parallel_for(size_t(0), other.before_mat_pool.size(), [&](size_t ii) {
					memcpy(before_mat_pool[ii], other.before_mat_pool[ii], Mem_Pool_Size * sizeof(DIC_Result_before_function_struct_3D));
					});
			},
			[&] {
				if (other.pool_mat != nullptr) {
					memcpy(pool_mat[0], other.pool_mat[0], width * height * sizeof(unsigned short));
				}
			},
			[&] {
				if (other.mem_mat != nullptr) {
					memcpy(mem_mat[0], other.mem_mat[0], width * height * sizeof(unsigned short));
				}
			},
			[&] {
				if (other.pm_mat != nullptr) {
					memcpy(pm_mat[0], other.pm_mat[0], width * height * sizeof(bool));
				}
			},
			[&] {
				if (other.pool_mat_bf != nullptr) {
					memcpy(pool_mat_bf[0], other.pool_mat_bf[0], width * height * sizeof(unsigned short));
				}
			},
			[&] {
				if (other.mem_mat_bf != nullptr) {
					memcpy(mem_mat_bf[0], other.mem_mat_bf[0], width * height * sizeof(unsigned short));
				}
			},
			[&] {
				if (other.pm_mat_bf != nullptr) {
					memcpy(pm_mat_bf[0], other.pm_mat_bf[0], width * height * sizeof(bool));
				}
			}
		);
	}
	void Image3D_Result::Delete3D_Result()
	{
			tbb::parallel_invoke(
				[&]() {
					if (pm_mat_bf != nullptr) {
						free(pm_mat_bf[0]);
						free(pm_mat_bf);
						pm_mat_bf = nullptr;
					}
				},
				[&]() {
					if (pool_mat_bf != nullptr) {
						free(pool_mat_bf[0]);
						free(pool_mat_bf);
						pool_mat_bf = nullptr;
					}
				},
				[&]() {
					if (mem_mat_bf != nullptr) {
						free(mem_mat_bf[0]);
						free(mem_mat_bf);
						mem_mat_bf = nullptr;
					}
				},
				[&]() {
					if (pm_mat != nullptr) {
						free(pm_mat[0]);
						free(pm_mat);
						pm_mat = nullptr;
					}
				},
				[&]() {
					if (pool_mat != nullptr) {
						free(pool_mat[0]);
						free(pool_mat);
						pool_mat = nullptr;
					}
				},
				[&]() {
					if (mem_mat != nullptr) {
						free(mem_mat[0]);
						free(mem_mat);
						mem_mat = nullptr;
					}
				},
				[&]() {
					if (!eg_mat_pool.empty()) {
						tbb::parallel_for(
							tbb::blocked_range<size_t>(0, eg_mat_pool.size()),
							[&](const tbb::blocked_range<size_t>& r) {
								for (size_t i = r.begin(); i < r.end(); ++i) {
									delete[] eg_mat_pool[i];
									eg_mat_pool[i] = nullptr;
								}
							}
						);
						eg_mat_pool.clear();
					}
				},
				[&]() {
					if (!before_mat_pool.empty()) {
						tbb::parallel_for(
							tbb::blocked_range<size_t>(0, before_mat_pool.size()),
							[&](const tbb::blocked_range<size_t>& r) {
								for (size_t i = r.begin(); i < r.end(); ++i) {
									delete[] before_mat_pool[i];
									before_mat_pool[i] = nullptr;
								}
							}
						);
						before_mat_pool.clear();
					}
				}
			);
	}
	Image3D_Result::~Image3D_Result()
	{
		Delete3D_Result();
	}


	//Mean mat
	Image2D_Mean::Image2D_Mean()
	{
		eg_mat = nullptr;
	}
	Image2D_Mean::Image2D_Mean(const Image2D_Mean& other)
	{
		if (other.eg_mat != nullptr)
		{
			width = other.width;
			height = other.height;

			// 分配并复制 eg_mat
			eg_mat = (Mean_struct**)malloc(height * sizeof(Mean_struct*));
			Mean_struct* ptr1d = (Mean_struct*)calloc(width * height, sizeof(Mean_struct));
			memcpy(ptr1d, other.eg_mat[0], width * height * sizeof(Mean_struct));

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
	Image2D_Mean::Image2D_Mean(int width, int height)
	{
		eg_mat = nullptr;
		Mean_struct* ptr1d = (Mean_struct*)calloc(width * height
			, sizeof(Mean_struct));
		eg_mat = (Mean_struct**)malloc(height * sizeof(Mean_struct*));

		for (int i = 0; i < height; i++)
		{
			eg_mat[i] = ptr1d + i * width;
		}

		this->width = width;
		this->height = height;
	}
	void Image2D_Mean::Set(int width, int height)
	{
		Delete2D_Mean();
		eg_mat = nullptr;
		Mean_struct* ptr1d = (Mean_struct*)calloc(width * height
			, sizeof(Mean_struct));
		eg_mat = (Mean_struct**)malloc(height * sizeof(Mean_struct*));

		for (int i = 0; i < height; i++)
		{
			eg_mat[i] = ptr1d + i * width;
		}

		this->width = width;
		this->height = height;
	}
	Image2D_Mean& Image2D_Mean::operator=(const Image2D_Mean& other)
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
			eg_mat = (Mean_struct**)malloc(height * sizeof(Mean_struct*));
			Mean_struct* ptr1d = (Mean_struct*)calloc(width * height, sizeof(Mean_struct));
			memcpy(ptr1d, other.eg_mat[0], width * height * sizeof(Mean_struct));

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
	void Image2D_Mean::Delete2D_Mean()
	{
		if (eg_mat == nullptr)
			return;
		free(eg_mat[0]);
		free(eg_mat);
		eg_mat = nullptr;
	}
	Image2D_Mean::~Image2D_Mean()
	{
		Delete2D_Mean();
	}

	//Hess mat
	Image2D_Hess::Image2D_Hess()
	{
		pool_index_1 = 0;
		mem_index_1 = 0;
		pool_index_2 = 0;
		mem_index_2 = 0;
	}
	Image2D_Hess::Image2D_Hess(int width, int height, DIC_order Or)
	{
		pool_mat_1 = nullptr;
		unsigned short* ptr1d_p = (unsigned short*)calloc(width * height
			, sizeof(unsigned short));
		pool_mat_1 = (unsigned short**)malloc(height * sizeof(unsigned short*));
		for (int i = 0; i < height; i++)
		{
			pool_mat_1[i] = ptr1d_p + i * width;
		}
		mem_mat_1 = nullptr;
		unsigned short* ptr1d_m = (unsigned short*)calloc(width * height
			, sizeof(unsigned short));
		mem_mat_1 = (unsigned short**)malloc(height * sizeof(unsigned short*));
		for (int i = 0; i < height; i++)
		{
			mem_mat_1[i] = ptr1d_m + i * width;
		}
		pm_mat_1 = nullptr;
		bool* ptr1d_pm = (bool*)calloc(width * height
			, sizeof(bool));
		pm_mat_1 = (bool**)malloc(height * sizeof(bool*));
		for (int i = 0; i < height; i++)
		{
			pm_mat_1[i] = ptr1d_pm + i * width;
			for (int j = 0; j < width; j++)
			{
				pm_mat_1[i][j] = false;
			}
		}


		pool_mat_2 = nullptr;
		unsigned short* ptr1d_pb = (unsigned short*)calloc(width * height
			, sizeof(unsigned short));
		pool_mat_2 = (unsigned short**)malloc(height * sizeof(unsigned short*));
		for (int i = 0; i < height; i++)
		{
			pool_mat_2[i] = ptr1d_pb + i * width;
		}
		mem_mat_2 = nullptr;
		unsigned short* ptr1d_mb = (unsigned short*)calloc(width * height
			, sizeof(unsigned short));
		mem_mat_2 = (unsigned short**)malloc(height * sizeof(unsigned short*));
		for (int i = 0; i < height; i++)
		{
			mem_mat_2[i] = ptr1d_mb + i * width;
		}
		pm_mat_2 = nullptr;
		bool* ptr1d_pmb = (bool*)calloc(width * height
			, sizeof(bool));
		pm_mat_2 = (bool**)malloc(height * sizeof(bool*));
		for (int i = 0; i < height; i++)
		{
			pm_mat_2[i] = ptr1d_pmb + i * width;
			for (int j = 0; j < width; j++)
			{
				pm_mat_2[i][j] = false;
			}
		}
		pool_index_1 = 0;
		mem_index_1 = 0;
		pool_index_2 = 0;
		mem_index_2 = 0;
		this->width = width;
		this->height = height;

		switch (Or)
		{
		case First_order:
		{
			valid_1 = true;
		}
		break;
		case Second_order:
		{
			valid_2 = true;
		}
		break;
		case D32_mixed:
		{
			valid_1 = true;
			valid_2 = true;
		}
		break;
		default:
		{
			valid_1 = true;

		}
		break;
		}
		this->width = width;
		this->height = height;
	}
	void Image2D_Hess::Set(int width, int height, DIC_order Or)
	{
		Delete2D_Hess();
		pool_mat_1 = nullptr;
		unsigned short* ptr1d_p = (unsigned short*)calloc(width * height
			, sizeof(unsigned short));
		pool_mat_1 = (unsigned short**)malloc(height * sizeof(unsigned short*));
		for (int i = 0; i < height; i++)
		{
			pool_mat_1[i] = ptr1d_p + i * width;
		}
		mem_mat_1 = nullptr;
		unsigned short* ptr1d_m = (unsigned short*)calloc(width * height
			, sizeof(unsigned short));
		mem_mat_1 = (unsigned short**)malloc(height * sizeof(unsigned short*));
		for (int i = 0; i < height; i++)
		{
			mem_mat_1[i] = ptr1d_m + i * width;
		}
		pm_mat_1 = nullptr;
		bool* ptr1d_pm = (bool*)calloc(width * height
			, sizeof(bool));
		pm_mat_1 = (bool**)malloc(height * sizeof(bool*));
		for (int i = 0; i < height; i++)
		{
			pm_mat_1[i] = ptr1d_pm + i * width;
			for (int j = 0; j < width; j++)
			{
				pm_mat_1[i][j] = false;
			}
		}


		pool_mat_2 = nullptr;
		unsigned short* ptr1d_pb = (unsigned short*)calloc(width * height
			, sizeof(unsigned short));
		pool_mat_2 = (unsigned short**)malloc(height * sizeof(unsigned short*));
		for (int i = 0; i < height; i++)
		{
			pool_mat_2[i] = ptr1d_pb + i * width;
		}
		mem_mat_2 = nullptr;
		unsigned short* ptr1d_mb = (unsigned short*)calloc(width * height
			, sizeof(unsigned short));
		mem_mat_2 = (unsigned short**)malloc(height * sizeof(unsigned short*));
		for (int i = 0; i < height; i++)
		{
			mem_mat_2[i] = ptr1d_mb + i * width;
		}
		pm_mat_2 = nullptr;
		bool* ptr1d_pmb = (bool*)calloc(width * height
			, sizeof(bool));
		pm_mat_2 = (bool**)malloc(height * sizeof(bool*));
		for (int i = 0; i < height; i++)
		{
			pm_mat_2[i] = ptr1d_pmb + i * width;
			for (int j = 0; j < width; j++)
			{
				pm_mat_2[i][j] = false;
			}
		}
		pool_index_1 = 0;
		mem_index_1 = 0;
		pool_index_2 = 0;
		mem_index_2 = 0;
		this->width = width;
		this->height = height;

		switch (Or)
		{
		case First_order:
		{
			valid_1 = true;
		}
		break;
		case Second_order:
		{
			valid_2 = true;
		}
		break;
		case D32_mixed:
		{
			valid_1 = true;
			valid_2 = true;
		}
		break;
		default:
		{
			valid_1 = true;

		}
		break;
		}
		this->width = width;
		this->height = height;
	}
	bool Image2D_Hess::hess_valid()
	{
		return valid_1 && eg_mat_pool_1.size();
	}
	bool Image2D_Hess::hess2_valid()
	{
		return valid_2 && eg_mat_pool_2.size();
	}
	bool Image2D_Hess::at_hess_valid(int pp, int qq)
	{
		return pm_mat_1[pp][qq];
	}
	bool Image2D_Hess::at_hess2_valid(int pp, int qq)
	{
		return pm_mat_2[pp][qq];
	}
	void Image2D_Hess::alloc_mem_hess(int pp, int qq)
	{
		std::lock_guard<std::mutex> lock(alloc_mutex);
		if (mem_index_1 == 0)
		{
			Hess_struct* pool_piece = new Hess_struct[Mem_Pool_Size];
			eg_mat_pool_1.push_back(pool_piece);
			Pixel_2D_struct_forHess* loc_piece = new Pixel_2D_struct_forHess[Mem_Pool_Size];
			for (int ii = 0; ii < Mem_Pool_Size; ii++)
			{
				loc_piece[ii].valid = false;
			}
			eg_mat_loc_1.push_back(loc_piece);
			pool_index_1++;
		}
		pool_mat_1[pp][qq] = pool_index_1 - 1;
		mem_mat_1[pp][qq] = mem_index_1;
		pm_mat_1[pp][qq] = true;
		eg_mat_loc_1[pool_index_1 - 1][mem_index_1].x = pp;
		eg_mat_loc_1[pool_index_1 - 1][mem_index_1].y = qq;
		eg_mat_loc_1[pool_index_1 - 1][mem_index_1].valid = true;
		if (mem_index_1 == (Mem_Pool_Size - 1))
		{
			mem_index_1 = 0;
		}
		else
		{
			mem_index_1++;
		}
	}
	void Image2D_Hess::alloc_mem_hess2(int pp, int qq)
	{
		std::lock_guard<std::mutex> lock(alloc_mutex);
		if (mem_index_2 == 0)
		{
			Hess_struct2* pool_piece = new Hess_struct2[Mem_Pool_Size];
			eg_mat_pool_2.push_back(pool_piece);
			Pixel_2D_struct_forHess* loc_piece = new Pixel_2D_struct_forHess[Mem_Pool_Size];
			for (int ii = 0; ii < Mem_Pool_Size; ii++)
			{
				loc_piece[ii].valid = false;
			}
			eg_mat_loc_2.push_back(loc_piece);
			pool_index_2++;
		}
		pool_mat_2[pp][qq] = pool_index_2 - 1;
		mem_mat_2[pp][qq] = mem_index_2;
		pm_mat_2[pp][qq] = true;
		eg_mat_loc_2[pool_index_2 - 1][mem_index_2].x = pp;
		eg_mat_loc_2[pool_index_2 - 1][mem_index_2].y = qq;
		eg_mat_loc_2[pool_index_2 - 1][mem_index_2].valid = true;

		if (mem_index_2 == (Mem_Pool_Size - 1))
		{
			mem_index_2 = 0;
		}
		else
		{
			mem_index_2++;
		}
	}
	Hess_struct& Image2D_Hess::at_hess(int pp, int qq)
	{
		return eg_mat_pool_1[pool_mat_1[pp][qq]][mem_mat_1[pp][qq]];
	}
	Hess_struct2& Image2D_Hess::at_hess2(int pp, int qq)
	{
		return eg_mat_pool_2[pool_mat_2[pp][qq]][mem_mat_2[pp][qq]];
	}
	Image2D_Hess::Image2D_Hess(const Image2D_Hess& other)
	{
		// 初始化成员变量，确保默认状态
		eg_mat_pool_1.clear();
		eg_mat_loc_1.clear();
		eg_mat_pool_2.clear();
		eg_mat_loc_2.clear();
		pool_mat_1 = nullptr;
		mem_mat_1 = nullptr;
		pm_mat_1 = nullptr;
		pool_mat_2 = nullptr;
		mem_mat_2 = nullptr;
		pm_mat_2 = nullptr;

		// 复制基本属性
		width = other.width;
		height = other.height;
		pool_index_1 = other.pool_index_1;
		mem_index_1 = other.mem_index_1;
		pool_index_2 = other.pool_index_2;
		mem_index_2 = other.mem_index_2;
		valid_1 = other.valid_1;
		valid_2 = other.valid_2;

		// 获取可用的硬件线程数
		const unsigned int num_threads = std::thread::hardware_concurrency();
		// 如果无法确定，则使用默认值
		const unsigned int thread_count = (num_threads > 0) ? num_threads : 8;

		// 创建任务队列
		std::vector<std::function<void()>> tasks;

		// 预先分配内存
		eg_mat_pool_1.resize(other.eg_mat_pool_1.size(), nullptr);
		eg_mat_loc_1.resize(other.eg_mat_loc_1.size(), nullptr);
		eg_mat_pool_2.resize(other.eg_mat_pool_2.size(), nullptr);
		eg_mat_loc_2.resize(other.eg_mat_loc_2.size(), nullptr);

		// 准备所有任务：每个内存块的拷贝都是一个独立任务

		// 1. 添加第一组池拷贝任务 - 分离Hess_struct和Pixel_2D_struct_forHess拷贝为不同任务
		for (int ii = 0; ii < other.eg_mat_pool_1.size(); ++ii) {
			// 添加Hess_struct拷贝任务
			tasks.push_back([this, &other, ii]() {
				Hess_struct* pool_piece = new Hess_struct[Mem_Pool_Size];
				memcpy(pool_piece, other.eg_mat_pool_1[ii], Mem_Pool_Size * sizeof(Hess_struct));
				eg_mat_pool_1[ii] = pool_piece;
				});

			// 添加Pixel_2D_struct_forHess拷贝任务
			tasks.push_back([this, &other, ii]() {
				Pixel_2D_struct_forHess* loc_piece = new Pixel_2D_struct_forHess[Mem_Pool_Size];
				memcpy(loc_piece, other.eg_mat_loc_1[ii], Mem_Pool_Size * sizeof(Pixel_2D_struct_forHess));
				eg_mat_loc_1[ii] = loc_piece;
				});
		}

		// 2. 添加第二组池拷贝任务 - 同样分离结构体拷贝
		for (int ii = 0; ii < other.eg_mat_pool_2.size(); ++ii) {
			// 添加Hess_struct2拷贝任务
			tasks.push_back([this, &other, ii]() {
				Hess_struct2* before_pool_piece = new Hess_struct2[Mem_Pool_Size];
				memcpy(before_pool_piece, other.eg_mat_pool_2[ii], Mem_Pool_Size * sizeof(Hess_struct2));
				eg_mat_pool_2[ii] = before_pool_piece;
				});

			// 添加Pixel_2D_struct_forHess拷贝任务
			tasks.push_back([this, &other, ii]() {
				Pixel_2D_struct_forHess* loc_piece = new Pixel_2D_struct_forHess[Mem_Pool_Size];
				memcpy(loc_piece, other.eg_mat_loc_2[ii], Mem_Pool_Size * sizeof(Pixel_2D_struct_forHess));
				eg_mat_loc_2[ii] = loc_piece;
				});
		}

		// 3. 添加第一组矩阵拷贝任务，细分成多个小任务
		if (other.pm_mat_1 != nullptr) {
			// 分配矩阵内存任务
			tasks.push_back([this, &other]() {
				// 分配大块内存
				unsigned short* ptr1d_p = (unsigned short*)calloc(width * height, sizeof(unsigned short));
				unsigned short* ptr1d_m = (unsigned short*)calloc(width * height, sizeof(unsigned short));
				bool* ptr1d_pm = (bool*)calloc(width * height, sizeof(bool));

				// 分配指针数组
				pool_mat_1 = (unsigned short**)malloc(height * sizeof(unsigned short*));
				mem_mat_1 = (unsigned short**)malloc(height * sizeof(unsigned short*));
				pm_mat_1 = (bool**)malloc(height * sizeof(bool*));

				// 设置指针数组
				for (int i = 0; i < height; i++) {
					pool_mat_1[i] = ptr1d_p + i * width;
					mem_mat_1[i] = ptr1d_m + i * width;
					pm_mat_1[i] = ptr1d_pm + i * width;
				}
				});

			// 分块拷贝数据任务
			const int block_size = height / thread_count + 1;
			for (unsigned int t = 0; t < thread_count; ++t) {
				int start_row = t * block_size;
				int end_row = std::min(start_row + block_size, height);

				if (start_row >= height) continue;

				tasks.push_back([this, &other, start_row, end_row]() {
					// 确保指针已初始化
					if (!pool_mat_1 || !mem_mat_1 || !pm_mat_1) return;

					size_t row_size = width * sizeof(unsigned short);
					size_t bool_row_size = width * sizeof(bool);

					for (int row = start_row; row < end_row; ++row) {
						// 计算源数据和目标数据的偏移
						size_t offset = row * width;
						unsigned short* dst_pool = pool_mat_1[row];
						unsigned short* dst_mem = mem_mat_1[row];
						bool* dst_pm = pm_mat_1[row];

						unsigned short* src_pool = other.pool_mat_1[0] + offset;
						unsigned short* src_mem = other.mem_mat_1[0] + offset;
						bool* src_pm = other.pm_mat_1[0] + offset;

						// 拷贝三种类型的数据
						memcpy(dst_pool, src_pool, row_size);
						memcpy(dst_mem, src_mem, row_size);
						memcpy(dst_pm, src_pm, bool_row_size);
					}
					});
			}
		}

		// 4. 添加第二组矩阵拷贝任务，细分成多个小任务
		if (other.pm_mat_2 != nullptr) {
			// 分配矩阵内存任务
			tasks.push_back([this, &other]() {
				// 分配大块内存
				unsigned short* ptr1d_pb = (unsigned short*)calloc(width * height, sizeof(unsigned short));
				unsigned short* ptr1d_mb = (unsigned short*)calloc(width * height, sizeof(unsigned short));
				bool* ptr1d_pmb = (bool*)calloc(width * height, sizeof(bool));

				// 分配指针数组
				pool_mat_2 = (unsigned short**)malloc(height * sizeof(unsigned short*));
				mem_mat_2 = (unsigned short**)malloc(height * sizeof(unsigned short*));
				pm_mat_2 = (bool**)malloc(height * sizeof(bool*));

				// 设置指针数组
				for (int i = 0; i < height; i++) {
					pool_mat_2[i] = ptr1d_pb + i * width;
					mem_mat_2[i] = ptr1d_mb + i * width;
					pm_mat_2[i] = ptr1d_pmb + i * width;
				}
				});

			// 分块拷贝数据任务
			const int block_size = height / thread_count + 1;
			for (unsigned int t = 0; t < thread_count; ++t) {
				int start_row = t * block_size;
				int end_row = std::min(start_row + block_size, height);

				if (start_row >= height) continue;

				tasks.push_back([this, &other, start_row, end_row]() {
					// 确保指针已初始化
					if (!pool_mat_2 || !mem_mat_2 || !pm_mat_2) return;

					size_t row_size = width * sizeof(unsigned short);
					size_t bool_row_size = width * sizeof(bool);

					for (int row = start_row; row < end_row; ++row) {
						// 计算源数据和目标数据的偏移
						size_t offset = row * width;
						unsigned short* dst_pool = pool_mat_2[row];
						unsigned short* dst_mem = mem_mat_2[row];
						bool* dst_pm = pm_mat_2[row];

						unsigned short* src_pool = other.pool_mat_2[0] + offset;
						unsigned short* src_mem = other.mem_mat_2[0] + offset;
						bool* src_pm = other.pm_mat_2[0] + offset;

						// 拷贝三种类型的数据
						memcpy(dst_pool, src_pool, row_size);
						memcpy(dst_mem, src_mem, row_size);
						memcpy(dst_pm, src_pm, bool_row_size);
					}
					});
			}
		}

		// 添加依赖任务管理（确保矩阵内存分配在拷贝之前完成）
		if (other.pm_mat_1 != nullptr || other.pm_mat_2 != nullptr) {
			// 任务重排序，确保内存分配任务先执行
			std::vector<std::function<void()>> reordered_tasks;

			// 定位内存分配任务的索引
			size_t pool_tasks_count = 2 * (other.eg_mat_pool_1.size() + other.eg_mat_pool_2.size());
			size_t mat1_alloc_index = pool_tasks_count;
			size_t mat2_alloc_index = (other.pm_mat_1 != nullptr) ?
				pool_tasks_count + 1 + thread_count :
				pool_tasks_count;

			// 首先添加内存分配任务
			if (other.pm_mat_1 != nullptr) {
				reordered_tasks.push_back(tasks[mat1_alloc_index]);
			}

			if (other.pm_mat_2 != nullptr) {
				reordered_tasks.push_back(tasks[mat2_alloc_index]);
			}

			// 然后添加其他任务，跳过已添加的内存分配任务
			for (size_t i = 0; i < tasks.size(); ++i) {
				if (i != mat1_alloc_index && i != mat2_alloc_index) {
					reordered_tasks.push_back(tasks[i]);
				}
			}

			tasks = std::move(reordered_tasks);
		}

		// 线程工作函数 - 每个线程从任务队列中取任务执行
		auto worker = [&tasks](int thread_id, std::atomic<size_t>& task_index, size_t total_tasks) {
			while (true) {
				// 原子操作获取下一个任务索引
				size_t current_task = task_index.fetch_add(1);
				if (current_task >= total_tasks) {
					break; // 没有任务了，退出线程
				}

				// 执行任务
				tasks[current_task]();
			}
			};

		// 创建任务计数器
		std::atomic<size_t> task_index(0);
		size_t total_tasks = tasks.size();

		// 创建并启动工作线程
		std::vector<std::thread> threads;
		for (unsigned int i = 0; i < thread_count; ++i) {
			threads.emplace_back(worker, i, std::ref(task_index), total_tasks);
		}

		// 等待所有线程完成
		for (auto& t : threads) {
			t.join();
		}
	}
	Image2D_Hess& Image2D_Hess::operator=(const Image2D_Hess& other)
	{
		if (this == &other)  // 防止自赋值
			return *this;

		// 释放旧的资源
		Delete2D_Hess();

		// 复制基本属性
		width = other.width;
		height = other.height;
		pool_index_1 = other.pool_index_1;
		mem_index_1 = other.mem_index_1;
		pool_index_2 = other.pool_index_2;
		mem_index_2 = other.mem_index_2;
		valid_1 = other.valid_1;
		valid_2 = other.valid_2;

		// 获取可用的硬件线程数
		const unsigned int num_threads = std::thread::hardware_concurrency();
		// 如果无法确定，则使用默认值
		const unsigned int thread_count = (num_threads > 0) ? num_threads : 8;

		// 创建任务队列
		std::vector<std::function<void()>> tasks;

		// 预先分配内存
		eg_mat_pool_1.resize(other.eg_mat_pool_1.size(), nullptr);
		eg_mat_loc_1.resize(other.eg_mat_loc_1.size(), nullptr);
		eg_mat_pool_2.resize(other.eg_mat_pool_2.size(), nullptr);
		eg_mat_loc_2.resize(other.eg_mat_loc_2.size(), nullptr);

		// 准备所有任务：每个内存块的拷贝都是一个独立任务

		// 1. 添加第一组池拷贝任务 - 分离Hess_struct和Pixel_2D_struct_forHess拷贝为不同任务
		for (int ii = 0; ii < other.eg_mat_pool_1.size(); ++ii) {
			// 添加Hess_struct拷贝任务
			tasks.push_back([this, &other, ii]() {
				Hess_struct* pool_piece = new Hess_struct[Mem_Pool_Size];
				memcpy(pool_piece, other.eg_mat_pool_1[ii], Mem_Pool_Size * sizeof(Hess_struct));
				eg_mat_pool_1[ii] = pool_piece;
				});

			// 添加Pixel_2D_struct_forHess拷贝任务
			tasks.push_back([this, &other, ii]() {
				Pixel_2D_struct_forHess* loc_piece = new Pixel_2D_struct_forHess[Mem_Pool_Size];
				memcpy(loc_piece, other.eg_mat_loc_1[ii], Mem_Pool_Size * sizeof(Pixel_2D_struct_forHess));
				eg_mat_loc_1[ii] = loc_piece;
				});
		}

		// 2. 添加第二组池拷贝任务 - 同样分离结构体拷贝
		for (int ii = 0; ii < other.eg_mat_pool_2.size(); ++ii) {
			// 添加Hess_struct2拷贝任务
			tasks.push_back([this, &other, ii]() {
				Hess_struct2* before_pool_piece = new Hess_struct2[Mem_Pool_Size];
				memcpy(before_pool_piece, other.eg_mat_pool_2[ii], Mem_Pool_Size * sizeof(Hess_struct2));
				eg_mat_pool_2[ii] = before_pool_piece;
				});

			// 添加Pixel_2D_struct_forHess拷贝任务
			tasks.push_back([this, &other, ii]() {
				Pixel_2D_struct_forHess* loc_piece = new Pixel_2D_struct_forHess[Mem_Pool_Size];
				memcpy(loc_piece, other.eg_mat_loc_2[ii], Mem_Pool_Size * sizeof(Pixel_2D_struct_forHess));
				eg_mat_loc_2[ii] = loc_piece;
				});
		}

		// 3. 添加第一组矩阵拷贝任务，细分成多个小任务
		if (other.pm_mat_1 != nullptr) {
			// 分配矩阵内存任务
			tasks.push_back([this, &other]() {
				// 分配大块内存
				unsigned short* ptr1d_p = (unsigned short*)calloc(width * height, sizeof(unsigned short));
				unsigned short* ptr1d_m = (unsigned short*)calloc(width * height, sizeof(unsigned short));
				bool* ptr1d_pm = (bool*)calloc(width * height, sizeof(bool));

				// 分配指针数组
				pool_mat_1 = (unsigned short**)malloc(height * sizeof(unsigned short*));
				mem_mat_1 = (unsigned short**)malloc(height * sizeof(unsigned short*));
				pm_mat_1 = (bool**)malloc(height * sizeof(bool*));

				// 设置指针数组
				for (int i = 0; i < height; i++) {
					pool_mat_1[i] = ptr1d_p + i * width;
					mem_mat_1[i] = ptr1d_m + i * width;
					pm_mat_1[i] = ptr1d_pm + i * width;
				}
				});

			// 分块拷贝数据任务
			const int block_size = height / thread_count + 1;
			for (unsigned int t = 0; t < thread_count; ++t) {
				int start_row = t * block_size;
				int end_row = std::min(start_row + block_size, height);

				if (start_row >= height) continue;

				tasks.push_back([this, &other, start_row, end_row]() {
					// 确保指针已初始化
					if (!pool_mat_1 || !mem_mat_1 || !pm_mat_1) return;

					size_t row_size = width * sizeof(unsigned short);
					size_t bool_row_size = width * sizeof(bool);

					for (int row = start_row; row < end_row; ++row) {
						// 计算源数据和目标数据的偏移
						size_t offset = row * width;
						unsigned short* dst_pool = pool_mat_1[row];
						unsigned short* dst_mem = mem_mat_1[row];
						bool* dst_pm = pm_mat_1[row];

						unsigned short* src_pool = other.pool_mat_1[0] + offset;
						unsigned short* src_mem = other.mem_mat_1[0] + offset;
						bool* src_pm = other.pm_mat_1[0] + offset;

						// 拷贝三种类型的数据
						memcpy(dst_pool, src_pool, row_size);
						memcpy(dst_mem, src_mem, row_size);
						memcpy(dst_pm, src_pm, bool_row_size);
					}
					});
			}
		}

		// 4. 添加第二组矩阵拷贝任务，细分成多个小任务
		if (other.pm_mat_2 != nullptr) {
			// 分配矩阵内存任务
			tasks.push_back([this, &other]() {
				// 分配大块内存
				unsigned short* ptr1d_pb = (unsigned short*)calloc(width * height, sizeof(unsigned short));
				unsigned short* ptr1d_mb = (unsigned short*)calloc(width * height, sizeof(unsigned short));
				bool* ptr1d_pmb = (bool*)calloc(width * height, sizeof(bool));

				// 分配指针数组
				pool_mat_2 = (unsigned short**)malloc(height * sizeof(unsigned short*));
				mem_mat_2 = (unsigned short**)malloc(height * sizeof(unsigned short*));
				pm_mat_2 = (bool**)malloc(height * sizeof(bool*));

				// 设置指针数组
				for (int i = 0; i < height; i++) {
					pool_mat_2[i] = ptr1d_pb + i * width;
					mem_mat_2[i] = ptr1d_mb + i * width;
					pm_mat_2[i] = ptr1d_pmb + i * width;
				}
				});

			// 分块拷贝数据任务
			const int block_size = height / thread_count + 1;
			for (unsigned int t = 0; t < thread_count; ++t) {
				int start_row = t * block_size;
				int end_row = std::min(start_row + block_size, height);

				if (start_row >= height) continue;

				tasks.push_back([this, &other, start_row, end_row]() {
					// 确保指针已初始化
					if (!pool_mat_2 || !mem_mat_2 || !pm_mat_2) return;

					size_t row_size = width * sizeof(unsigned short);
					size_t bool_row_size = width * sizeof(bool);

					for (int row = start_row; row < end_row; ++row) {
						// 计算源数据和目标数据的偏移
						size_t offset = row * width;
						unsigned short* dst_pool = pool_mat_2[row];
						unsigned short* dst_mem = mem_mat_2[row];
						bool* dst_pm = pm_mat_2[row];

						unsigned short* src_pool = other.pool_mat_2[0] + offset;
						unsigned short* src_mem = other.mem_mat_2[0] + offset;
						bool* src_pm = other.pm_mat_2[0] + offset;

						// 拷贝三种类型的数据
						memcpy(dst_pool, src_pool, row_size);
						memcpy(dst_mem, src_mem, row_size);
						memcpy(dst_pm, src_pm, bool_row_size);
					}
					});
			}
		}

		// 添加依赖任务管理（确保矩阵内存分配在拷贝之前完成）
		if (other.pm_mat_1 != nullptr || other.pm_mat_2 != nullptr) {
			// 任务重排序，确保内存分配任务先执行
			std::vector<std::function<void()>> reordered_tasks;

			// 定位内存分配任务的索引
			size_t pool_tasks_count = 2 * (other.eg_mat_pool_1.size() + other.eg_mat_pool_2.size());
			size_t mat1_alloc_index = pool_tasks_count;
			size_t mat2_alloc_index = (other.pm_mat_1 != nullptr) ?
				pool_tasks_count + 1 + thread_count :
				pool_tasks_count;

			// 首先添加内存分配任务
			if (other.pm_mat_1 != nullptr) {
				reordered_tasks.push_back(tasks[mat1_alloc_index]);
			}

			if (other.pm_mat_2 != nullptr) {
				reordered_tasks.push_back(tasks[mat2_alloc_index]);
			}

			// 然后添加其他任务，跳过已添加的内存分配任务
			for (size_t i = 0; i < tasks.size(); ++i) {
				if (i != mat1_alloc_index && i != mat2_alloc_index) {
					reordered_tasks.push_back(tasks[i]);
				}
			}

			tasks = std::move(reordered_tasks);
		}

		// 线程工作函数 - 每个线程从任务队列中取任务执行
		auto worker = [&tasks](int thread_id, std::atomic<size_t>& task_index, size_t total_tasks) {
			while (true) {
				// 原子操作获取下一个任务索引
				size_t current_task = task_index.fetch_add(1);
				if (current_task >= total_tasks) {
					break; // 没有任务了，退出线程
				}

				// 执行任务
				tasks[current_task]();
			}
			};

		// 创建任务计数器
		std::atomic<size_t> task_index(0);
		size_t total_tasks = tasks.size();

		// 创建并启动工作线程
		std::vector<std::thread> threads;
		for (unsigned int i = 0; i < thread_count; ++i) {
			threads.emplace_back(worker, i, std::ref(task_index), total_tasks);
		}

		// 等待所有线程完成
		for (auto& t : threads) {
			t.join();
		}

		return *this;
	}
	void Image2D_Hess::Delete2D_Hess()
	{
		if (pm_mat_2 != nullptr)
		{
			free(pm_mat_2[0]);
			free(pm_mat_2);
			pm_mat_2 = nullptr;
		}
		if (pool_mat_2 != nullptr)
		{
			free(pool_mat_2[0]);
			free(pool_mat_2);
			pool_mat_2 = nullptr;
		}
		if (mem_mat_2 != nullptr)
		{
			free(mem_mat_2[0]);
			free(mem_mat_2);
			mem_mat_2 = nullptr;
		}
		if (pm_mat_1 != nullptr)
		{
			free(pm_mat_1[0]);
			free(pm_mat_1);
			pm_mat_1 = nullptr;
		}
		if (pool_mat_1 != nullptr)
		{
			free(pool_mat_1[0]);
			free(pool_mat_1);
			pool_mat_1 = nullptr;
		}
		if (mem_mat_1 != nullptr)
		{
			free(mem_mat_1[0]);
			free(mem_mat_1);
			mem_mat_1 = nullptr;
		}
		for (int i = 0; i < eg_mat_pool_1.size(); ++i)
		{
			delete[] eg_mat_pool_1[i];
			eg_mat_pool_1[i] = nullptr;
			delete[] eg_mat_loc_1[i];
			eg_mat_loc_1[i] = nullptr;
		}
		eg_mat_pool_1.clear();
		eg_mat_loc_1.clear();
		for (int i = 0; i < eg_mat_pool_2.size(); ++i)
		{
			delete[] eg_mat_pool_2[i];
			eg_mat_pool_2[i] = nullptr;
			delete[] eg_mat_loc_2[i];
			eg_mat_loc_2[i] = nullptr;
		}
		eg_mat_pool_2.clear();
		eg_mat_loc_2.clear();
	}
	Image2D_Hess::~Image2D_Hess()
	{
		Delete2D_Hess();
	}

	//InterpCoef mat
	Image2D_InterpCoef::Image2D_InterpCoef()
	{
		eg_mat = nullptr;
	}
	Image2D_InterpCoef::Image2D_InterpCoef(int width, int height, bool eg)
	{
		Delete2D_InterpCoef();
		if (eg)
		{
			eg_mat = nullptr;
			InterpCoef_struct* ptr1d = (InterpCoef_struct*)calloc(width * height
				, sizeof(InterpCoef_struct));
			eg_mat = (InterpCoef_struct**)malloc(height * sizeof(InterpCoef_struct*));

			for (int i = 0; i < height; i++)
			{
				eg_mat[i] = ptr1d + i * width;
			}
		}
		bool* valid_ptr1d = (bool*)calloc(width * height, sizeof(bool));
		valid_mat = (bool**)malloc(height * sizeof(bool*));
		for (int i = 0; i < height; ++i)
		{
			valid_mat[i] = valid_ptr1d + i * width;
		}
		this->width = width;
		this->height = height;
	}
	void Image2D_InterpCoef::Set(int width, int height, bool eg)
	{
		Delete2D_InterpCoef();
		if (eg)
		{
			eg_mat = nullptr;
			InterpCoef_struct* ptr1d = (InterpCoef_struct*)calloc(width * height
				, sizeof(InterpCoef_struct));
			eg_mat = (InterpCoef_struct**)malloc(height * sizeof(InterpCoef_struct*));

			for (int i = 0; i < height; i++)
			{
				eg_mat[i] = ptr1d + i * width;
			}
		}
		bool* valid_ptr1d = (bool*)calloc(width * height, sizeof(bool));
		valid_mat = (bool**)malloc(height * sizeof(bool*));
		for (int i = 0; i < height; ++i)
		{
			valid_mat[i] = valid_ptr1d + i * width;
		}
		this->width = width;
		this->height = height;
	}
	Image2D_InterpCoef::Image2D_InterpCoef(const Image2D_InterpCoef& other)
	{
		if (other.eg_mat != nullptr)
		{
			width = other.width;
			height = other.height;
			
			// 分配并复制 eg_mat
			eg_mat = (InterpCoef_struct**)malloc(height * sizeof(InterpCoef_struct*));
			InterpCoef_struct* ptr1d = (InterpCoef_struct*)calloc(width * height, sizeof(InterpCoef_struct));
			memcpy(ptr1d, other.eg_mat[0], width * height * sizeof(InterpCoef_struct));

			for (int i = 0; i < height; ++i)
			{
				eg_mat[i] = ptr1d + i * width;
			}

			valid_mat = (bool**)malloc(height * sizeof(bool*));
			bool* ptr1db = (bool*)calloc(width * height, sizeof(bool));
			memcpy(ptr1db, other.valid_mat[0], width * height * sizeof(bool));

			for (int i = 0; i < height; ++i)
			{
				valid_mat[i] = ptr1db + i * width;
			}
			
		}
		else
		{
			eg_mat = nullptr;
			valid_mat = nullptr;
			width = height = 0;
		}
	}
	Image2D_InterpCoef& Image2D_InterpCoef::operator=(const Image2D_InterpCoef& other)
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
			eg_mat = (InterpCoef_struct**)malloc(height * sizeof(InterpCoef_struct*));
			InterpCoef_struct* ptr1d = (InterpCoef_struct*)calloc(width * height, sizeof(InterpCoef_struct));
			memcpy(ptr1d, other.eg_mat[0], width * height * sizeof(InterpCoef_struct));

			for (int i = 0; i < height; ++i)
			{
				eg_mat[i] = ptr1d + i * width;
			}
			valid_mat = (bool**)malloc(height * sizeof(bool*));
			bool* ptr1db = (bool*)calloc(width * height, sizeof(bool));
			memcpy(ptr1db, other.valid_mat[0], width* height * sizeof(bool));

			for (int i = 0; i < height; ++i)
			{
				valid_mat[i] = ptr1db + i * width;
			}
		}
		else
		{
			eg_mat = nullptr;
			valid_mat = nullptr;
			width = height = 0;
		}

		return *this;
	}
	void Image2D_InterpCoef::Reset_InterpCoef(int width, int height)
	{
		if (this->width != width || this->height != height)
		{
			Set(width, height);
		}
		else
		{
			if (valid_mat != nullptr)
			{
				free(valid_mat[0]);
				free(valid_mat);
				valid_mat = nullptr;
			}
			bool* valid_ptr1d = (bool*)calloc(width * height, sizeof(bool));
			valid_mat = (bool**)malloc(height * sizeof(bool*));
			for (int i = 0; i < height; ++i)
			{
				valid_mat[i] = valid_ptr1d + i * width;
			}
		}
	}
	void Image2D_InterpCoef::Delete2D_InterpCoef()
	{
		if (eg_mat != nullptr)
		{
			free(eg_mat[0]);
			free(eg_mat);
			eg_mat = nullptr;
		}
		if (valid_mat != nullptr)
		{
			free(valid_mat[0]);
			free(valid_mat);
			valid_mat = nullptr;
		}
	}
	Image2D_InterpCoef::~Image2D_InterpCoef()
	{
		Delete2D_InterpCoef();
	}


	//2D Mask
	Image2D_Mask::Image2D_Mask()
	{
	}
	Image2D_Mask::Image2D_Mask(int width, int height)
	{
		eg_mat = Eigen::MatrixXf::Ones(height, width);
		this->width = width;
		this->height = height;
		roi_mat = cv::Rect(0, 0,
			width, height);
	}
	Image2D_Mask::Image2D_Mask(int width, int height, int point_x_begin, int point_x_end
		, int point_y_begin, int point_y_end)
	{
		eg_mat = Eigen::MatrixXf::Zero(height, width);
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

	Image2D_Mask::Image2D_Mask(std::string file_path, int gray_value, bool valid_mode)
	{
		auto cv_mat = cv::imread(file_path, cv::IMREAD_GRAYSCALE);

		if (!cv_mat.data)
		{
			//throw std::string("Fail to load file: " + file_path);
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

	Image2D_Mask::Image2D_Mask(cv::Mat image_mat, int gray_value, bool valid_mode)
	{
		if (!image_mat.data)
		{
			//throw std::string("Mat data error");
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
	void Image2D_Mask::load(std::string file_path)
	{
		auto cv_mat = cv::imread(file_path, cv::IMREAD_GRAYSCALE);

		if (!cv_mat.data)
		{
			//throw std::string("Fail to load file: " + file_path);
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
	Image2D::Image2D()
	{
		load_valid_image = false;
	}
	void Image2D::set(int width, int height)
	{
		eg_mat = Eigen::MatrixXf::Zero(height, width);
		eg_mat_fft = Eigen::MatrixXf::Zero(height, width);
		this->width = width;
		this->height = height;
		mask_mat = Image2D_Mask(width, height);
		mask_mat_ref = Image2D_Mask(width, height);
	}

	Image2D::Image2D(std::string file_path, DIC_Params Dp)
	{
		load_valid_image = false;

		QString qpath = QString::fromStdString(file_path);
		QFileInfo finfo(qpath);

		// 判断文件后缀是否为 .msdatainfo
		if (finfo.suffix().toLower() == "msdatainfo")
		{
			QFile file(qpath);
			if (!file.open(QIODevice::ReadOnly))
			{
				load_valid_image = false;
				return;
			}

			QByteArray fileData = file.readAll();
			file.close();

			if (fileData.size() < static_cast<int>(sizeof(unsigned int) * 2))
			{
				load_valid_image = false;
				return;
			}

			const char* ptr = fileData.constData();
			size_t cur = 0;

			unsigned int width = 0, height = 0;
			IS_mode format;
			size_t serial = 0, frameId = 0, time_now = 0, timestamp = 0;
			float exposure = 0.0f, gain = 0.0f, Ts = 0.0f, Tb = 0.0f;

			// 与 getMsdatainfo 完全一致的解析方式
			memcpy(&width, ptr + cur, sizeof(width)); cur += sizeof(width);
			memcpy(&height, ptr + cur, sizeof(height)); cur += sizeof(height);
			memcpy(&format, ptr + cur, sizeof(format)); cur += sizeof(format);
			memcpy(&serial, ptr + cur, sizeof(serial)); cur += sizeof(serial);
			memcpy(&frameId, ptr + cur, sizeof(frameId)); cur += sizeof(frameId);
			memcpy(&time_now, ptr + cur, sizeof(time_now)); cur += sizeof(time_now);
			memcpy(&timestamp, ptr + cur, sizeof(timestamp)); cur += sizeof(timestamp);
			memcpy(&exposure, ptr + cur, sizeof(exposure)); cur += sizeof(exposure);
			memcpy(&gain, ptr + cur, sizeof(gain)); cur += sizeof(gain);
			memcpy(&Ts, ptr + cur, sizeof(Ts)); cur += sizeof(Ts);
			memcpy(&Tb, ptr + cur, sizeof(Tb)); cur += sizeof(Tb);

			imag_info.exposure_time = exposure;
			imag_info.gain_time = gain;
			imag_info.T_b = Tb;
			imag_info.T_s = Ts;
			imag_info.system_time = time_now; 
			imag_info.camera_time = timestamp;
			imag_info.real_time = true;

			// 在相同目录下查找同名图片
			QString dirPath = finfo.absolutePath();
			QString baseName = finfo.completeBaseName();
			QDir dir(dirPath);

			QStringList nameFilters;
			nameFilters << "*.bmp" << "*.png" << "*.jpg" << "*.jpeg" << "*.tif" << "*.tiff"
				<< "*.BMP" << "*.PNG" << "*.JPG" << "*.JPEG" << "*.TIF" << "*.TIFF";
			QFileInfoList imageFiles = dir.entryInfoList(nameFilters, QDir::Files);

			QString imagePath;
			for (const QFileInfo& imgInfo : imageFiles)
			{
				if (imgInfo.completeBaseName() == baseName)
				{
					imagePath = imgInfo.absoluteFilePath();
					break;
				}
			}

			// 如果找到匹配图片，则加载
			if (!imagePath.isEmpty())
			{
				cv_mat = cv::imread(imagePath.toStdString(), cv::IMREAD_GRAYSCALE);
			}
			else
			{
				load_valid_image = false;
				return;
			}
		}
		else
		{
			imag_info = Image_Struct();
			cv_mat = cv::imread(file_path, cv::IMREAD_GRAYSCALE);
		}
		if (!cv_mat.data)
		{
			load_valid_image = false;
			return;
		}

		if (Dp.gaussion_R > 0)
		{
			cv::GaussianBlur(cv_mat, cv_mat, cv::Size(Dp.gaussion_R * 2 + 1, Dp.gaussion_R * 2 + 1), 0);
		}

		// 初始化类成员
		this->file_path = file_path;
		this->width = cv_mat.cols;
		this->height = cv_mat.rows;
		eg_mat.resize(this->height, this->width);
		eg_mat_fft.resize(this->height, this->width);
		cv::cv2eigen(cv_mat, eg_mat);
		mask_mat = Image2D_Mask(this->width, this->height);
		mask_mat_ref = Image2D_Mask(this->width, this->height);
		DIC_P = Dp;
		load_valid_image = true;
	}
	Image2D::Image2D(std::string file_path, size_t file_path_point, Image_Struct imag_infos, DIC_Params Dp)
	{
		imag_info = imag_infos;
		load_valid_image = false; 
		FILE* fp = nullptr;
		std::string filename = file_path;
		ms_point = file_path_point;
		std::wstring wfilename(filename.begin(), filename.end());
		if (_wfopen_s(&fp, wfilename.c_str(), L"rb") != 0 || fp == nullptr) {
			load_valid_image = false;
			return;
		}
		if (_fseeki64(fp, static_cast<__int64>(file_path_point), SEEK_SET) != 0) {
			fclose(fp);
			load_valid_image = false;
			return;
		}

		try {
			long long bufferSize = static_cast<long long>(imag_infos.mulf) * imag_infos.width * imag_infos.height;
			unsigned char* buff = static_cast<unsigned char*>(malloc(bufferSize));
			if (!buff) {
				fclose(fp);
				load_valid_image = false;
				return;
			}
			size_t read_size = fread(buff, 1, bufferSize, fp);
			fclose(fp);

			if (read_size != bufferSize) {
				free(buff);
				load_valid_image = false;
				return;
			}
			if (imag_infos.mulf == 1) {
				cv_mat = cv::Mat(imag_infos.height, imag_infos.width, CV_8UC1, buff).clone(); // 灰度图
			}
			else if (imag_infos.mulf == 3) {
				cv_mat = cv::Mat(imag_infos.height, imag_infos.width, CV_8UC3, buff).clone(); // RGB图
				cv::cvtColor(cv_mat, cv_mat, cv::COLOR_BGR2GRAY);
			}
			else {
				free(buff);
				load_valid_image = false;
				return;
			}

			free(buff);
			if (Dp.gaussion_R > 0) {
				cv::GaussianBlur(cv_mat, cv_mat, cv::Size(Dp.gaussion_R * 2 + 1, Dp.gaussion_R * 2 + 1), 0);
			}
			this->file_path = file_path;
			width = cv_mat.cols;
			height = cv_mat.rows;
			eg_mat.resize(height, width);
			eg_mat_fft.resize(height, width);
			cv::cv2eigen(cv_mat, eg_mat);  // OpenCV Mat 转 Eigen
			mask_mat = Image2D_Mask(width, height);
			mask_mat_ref = Image2D_Mask(width, height);
			DIC_P = Dp;

			load_valid_image = true;
		}
		catch (const std::exception&) {
			fclose(fp);
			load_valid_image = false;
		}
	}
	Image2D::Image2D(cv::Mat image_mat, Image_Struct imag_infos, DIC_Params Dp)
	{
		imag_info = imag_infos;
		load_valid_image = false;
		if (!image_mat.data)
		{
			load_valid_image = false;
			return;
		}
		if (image_mat.channels() == 3)
		{
			cv::cvtColor(image_mat, cv_mat, cv::COLOR_BGR2GRAY);
		}
		else if (image_mat.channels() == 1)
		{
			cv_mat = image_mat;
		}
		if (Dp.gaussion_R > 0)
		{
			cv::GaussianBlur(cv_mat, cv_mat, cv::Size(Dp.gaussion_R * 2 + 1, Dp.gaussion_R * 2 + 1), 0);
		}
		this->file_path = "USER";
		width = cv_mat.cols;
		height = cv_mat.rows;
		eg_mat.resize(height, width);
		eg_mat_fft.resize(height, width);

		cv::cv2eigen(cv_mat, eg_mat);
		mask_mat = Image2D_Mask(width, height);
		mask_mat_ref = Image2D_Mask(width, height);
		DIC_P = Dp;
		load_valid_image = true;
	}
	Image2D::~Image2D()
	{
		if (base_cols_value != nullptr)
		{
			delete[] base_cols_value;
			base_cols_value = nullptr;
		}
		if (base_rows_value != nullptr)
		{
			delete[] base_rows_value;
			base_rows_value = nullptr;
		}
	}

	void Image2D::load_msdatainfo(std::string file_path, DIC_Params Dp)
	{
		QString qpath = QString::fromStdString(file_path);
		QFileInfo finfo(qpath);
		imag_info = Image_Struct();
		// 必须是 .msdatainfo 文件，否则直接返回无效
		if (finfo.suffix().toLower() != "msdatainfo")
		{
			load_valid_image = false;
			return;
		}

		QFile file(qpath);
		if (!file.open(QIODevice::ReadOnly))
		{
			load_valid_image = false;
			return;
		}

		QByteArray fileData = file.readAll();
		file.close();

		// 基本数据长度检查（防止无效文件）
		if (fileData.size() < static_cast<int>(sizeof(unsigned int) * 2))
		{
			load_valid_image = false;
			return;
		}

		const char* ptr = fileData.constData();
		size_t cur = 0;

		IS_mode format;
		size_t serial = 0, frameId = 0, time_now = 0, timestamp = 0;
		float exposure = 0.0f, gain = 0.0f, Ts = 0.0f, Tb = 0.0f;

		memcpy(&width, ptr + cur, sizeof(width)); cur += sizeof(width);
		memcpy(&height, ptr + cur, sizeof(height)); cur += sizeof(height);
		memcpy(&format, ptr + cur, sizeof(format)); cur += sizeof(format);
		memcpy(&serial, ptr + cur, sizeof(serial)); cur += sizeof(serial);
		memcpy(&frameId, ptr + cur, sizeof(frameId)); cur += sizeof(frameId);
		memcpy(&time_now, ptr + cur, sizeof(time_now)); cur += sizeof(time_now);
		memcpy(&timestamp, ptr + cur, sizeof(timestamp)); cur += sizeof(timestamp);
		memcpy(&exposure, ptr + cur, sizeof(exposure)); cur += sizeof(exposure);
		memcpy(&gain, ptr + cur, sizeof(gain)); cur += sizeof(gain);
		memcpy(&Ts, ptr + cur, sizeof(Ts)); cur += sizeof(Ts);
		memcpy(&Tb, ptr + cur, sizeof(Tb)); cur += sizeof(Tb);
		imag_info.exposure_time = exposure;
		imag_info.gain_time = gain;
		imag_info.T_b = Tb;
		imag_info.T_s = Ts;
		imag_info.system_time = time_now;
		imag_info.camera_time = timestamp;
		imag_info.real_time = true;
		// 匹配同名图像文件
		QString dirPath = finfo.absolutePath();
		QString baseName = finfo.completeBaseName();
		QDir dir(dirPath);

		QStringList nameFilters;
		nameFilters << "*.bmp" << "*.png" << "*.jpg" << "*.jpeg" << "*.tif" << "*.tiff"
			<< "*.BMP" << "*.PNG" << "*.JPG" << "*.JPEG" << "*.TIF" << "*.TIFF";
		QFileInfoList imageFiles = dir.entryInfoList(nameFilters, QDir::Files);

		QString imagePath;
		for (const QFileInfo& imgInfo : imageFiles)
		{
			if (imgInfo.completeBaseName() == baseName)
			{
				imagePath = imgInfo.absoluteFilePath();
				break;
			}
		}

		if (imagePath.isEmpty())
		{
			load_valid_image = false;
			return;
		}

		// 从匹配的图像路径读取灰度图
		cv_mat = cv::imread(imagePath.toStdString(), cv::IMREAD_GRAYSCALE);
		if (!cv_mat.data)
		{
			load_valid_image = false;
			return;
		}

		// 高斯滤波
		if (Dp.gaussion_R > 0)
		{
			cv::GaussianBlur(cv_mat, cv_mat, cv::Size(Dp.gaussion_R * 2 + 1, Dp.gaussion_R * 2 + 1), 0);
		}

		// 初始化数据，与原load完全一致
		this->file_path = file_path;
		this->width = cv_mat.cols;
		this->height = cv_mat.rows;
		eg_mat.resize(this->height, this->width);
		eg_mat_fft.resize(this->height, this->width);
		need_stop = false;
		cv::cv2eigen(cv_mat, eg_mat);
		mask_mat = Image2D_Mask(this->width, this->height);
		mask_mat_ref = Image2D_Mask(this->width, this->height);
		DIC_P = Dp;
		load_valid_image = true;
	}
	void Image2D::load_msdatainfo(std::string file_path)
	{
		QString qpath = QString::fromStdString(file_path);
		QFileInfo finfo(qpath);

		imag_info = Image_Struct();
		// 必须是 .msdatainfo 文件，否则直接返回无效
		if (finfo.suffix().toLower() != "msdatainfo")
		{
			load_valid_image = false;
			return;
		}

		QFile file(qpath);
		if (!file.open(QIODevice::ReadOnly))
		{
			load_valid_image = false;
			return;
		}

		QByteArray fileData = file.readAll();
		file.close();

		// 基本数据长度检查（防止无效文件）
		if (fileData.size() < static_cast<int>(sizeof(unsigned int) * 2))
		{
			load_valid_image = false;
			return;
		}

		const char* ptr = fileData.constData();
		size_t cur = 0;

		IS_mode format;
		size_t serial = 0, frameId = 0, time_now = 0, timestamp = 0;
		float exposure = 0.0f, gain = 0.0f, Ts = 0.0f, Tb = 0.0f;

		memcpy(&width, ptr + cur, sizeof(width)); cur += sizeof(width);
		memcpy(&height, ptr + cur, sizeof(height)); cur += sizeof(height);
		memcpy(&format, ptr + cur, sizeof(format)); cur += sizeof(format);
		memcpy(&serial, ptr + cur, sizeof(serial)); cur += sizeof(serial);
		memcpy(&frameId, ptr + cur, sizeof(frameId)); cur += sizeof(frameId);
		memcpy(&time_now, ptr + cur, sizeof(time_now)); cur += sizeof(time_now);
		memcpy(&timestamp, ptr + cur, sizeof(timestamp)); cur += sizeof(timestamp);
		memcpy(&exposure, ptr + cur, sizeof(exposure)); cur += sizeof(exposure);
		memcpy(&gain, ptr + cur, sizeof(gain)); cur += sizeof(gain);
		memcpy(&Ts, ptr + cur, sizeof(Ts)); cur += sizeof(Ts);
		memcpy(&Tb, ptr + cur, sizeof(Tb)); cur += sizeof(Tb);

		imag_info.exposure_time = exposure;
		imag_info.gain_time = gain;
		imag_info.T_b = Tb;
		imag_info.T_s = Ts;
		imag_info.system_time = time_now;
		imag_info.camera_time = timestamp;
		imag_info.real_time = true;
		// 匹配同名图像文件
		QString dirPath = finfo.absolutePath();
		QString baseName = finfo.completeBaseName();
		QDir dir(dirPath);

		QStringList nameFilters;
		nameFilters << "*.bmp" << "*.png" << "*.jpg" << "*.jpeg" << "*.tif" << "*.tiff"
			<< "*.BMP" << "*.PNG" << "*.JPG" << "*.JPEG" << "*.TIF" << "*.TIFF";
		QFileInfoList imageFiles = dir.entryInfoList(nameFilters, QDir::Files);

		QString imagePath;
		for (const QFileInfo& imgInfo : imageFiles)
		{
			if (imgInfo.completeBaseName() == baseName)
			{
				imagePath = imgInfo.absoluteFilePath();
				break;
			}
		}

		if (imagePath.isEmpty())
		{
			load_valid_image = false;
			return;
		}

		// 从匹配的图像路径读取灰度图
		cv_mat = cv::imread(imagePath.toStdString(), cv::IMREAD_GRAYSCALE);
		if (!cv_mat.data)
		{
			load_valid_image = false;
			return;
		}

		// 高斯滤波
		if (DIC_P.gaussion_R > 0)
		{
			cv::GaussianBlur(cv_mat, cv_mat, cv::Size(DIC_P.gaussion_R * 2 + 1, DIC_P.gaussion_R * 2 + 1), 0);
		}

		// 初始化数据，与原load完全一致
		this->file_path = file_path;
		this->width = cv_mat.cols;
		this->height = cv_mat.rows;
		eg_mat.resize(this->height, this->width);
		eg_mat_fft.resize(this->height, this->width);
		need_stop = false;
		cv::cv2eigen(cv_mat, eg_mat);
		mask_mat = Image2D_Mask(this->width, this->height);
		mask_mat_ref = Image2D_Mask(this->width, this->height);
		load_valid_image = true;
	}
	void Image2D::load_msdata(std::string file_path, size_t point, Image_Struct imag_infos, DIC_Params Dp)
	{
		imag_info = imag_infos;
		load_valid_image = false;
		FILE* fp = nullptr;
		std::string filename = file_path;
		std::wstring wfilename(filename.begin(), filename.end());
		ms_point = point;
		// 打开文件
		if (_wfopen_s(&fp, wfilename.c_str(), L"rb") != 0 || fp == nullptr)
		{
			load_valid_image = false;
			return;
		}

		// 定位到指定偏移位置
		if (_fseeki64(fp, static_cast<__int64>(point), SEEK_SET) != 0)
		{
			fclose(fp);
			load_valid_image = false;
			return;
		}

		try
		{
			// 计算缓冲区大小：mulf × width × height
			long long bufferSize = static_cast<long long>(imag_infos.mulf) * imag_infos.width * imag_infos.height;
			unsigned char* buff = static_cast<unsigned char*>(malloc(bufferSize));
			if (!buff)
			{
				fclose(fp);
				load_valid_image = false;
				return;
			}

			// 读取图像数据
			size_t read_size = fread(buff, 1, bufferSize, fp);
			fclose(fp);

			if (read_size != bufferSize)
			{
				free(buff);
				load_valid_image = false;
				return;
			}

			// 根据通道数生成OpenCV图像
			if (imag_infos.mulf == 1)
			{
				cv_mat = cv::Mat(imag_infos.height, imag_infos.width, CV_8UC1, buff).clone();
			}
			else if (imag_infos.mulf == 3)
			{
				cv_mat = cv::Mat(imag_infos.height, imag_infos.width, CV_8UC3, buff).clone();
				cv::cvtColor(cv_mat, cv_mat, cv::COLOR_BGR2GRAY);
			}
			else
			{
				free(buff);
				load_valid_image = false;
				return;
			}

			free(buff);

			// 高斯滤波
			if (Dp.gaussion_R > 0)
			{
				cv::GaussianBlur(cv_mat, cv_mat, cv::Size(Dp.gaussion_R * 2 + 1, Dp.gaussion_R * 2 + 1), 0);
			}

			// 初始化成员变量
			this->file_path = file_path;
			width = cv_mat.cols;
			height = cv_mat.rows;
			eg_mat.resize(height, width);
			eg_mat_fft.resize(height, width);
			need_stop = false;
			cv::cv2eigen(cv_mat, eg_mat);
			mask_mat = Image2D_Mask(width, height);
			mask_mat_ref = Image2D_Mask(width, height);
			DIC_P = Dp;

			load_valid_image = true;
		}
		catch (const std::exception&)
		{
			fclose(fp);
			load_valid_image = false;
		}
	}
	void Image2D::load_msdata(std::string file_path, size_t point, Image_Struct imag_infos)
	{
		imag_info = imag_infos;
		load_valid_image = false;
		FILE* fp = nullptr;

		ms_point = point;
		std::wstring wfilename(file_path.begin(), file_path.end());
		if (_wfopen_s(&fp, wfilename.c_str(), L"rb") != 0 || fp == nullptr)
		{
			load_valid_image = false;
			return;
		}

		// 移动文件指针到指定偏移
		if (_fseeki64(fp, static_cast<__int64>(point), SEEK_SET) != 0)
		{
			fclose(fp);
			load_valid_image = false;
			return;
		}

		try
		{
			// 计算缓冲区大小：mulf × width × height
			long long bufferSize = static_cast<long long>(imag_infos.mulf) * imag_infos.width * imag_infos.height;
			unsigned char* buff = static_cast<unsigned char*>(malloc(bufferSize));
			if (!buff)
			{
				fclose(fp);
				load_valid_image = false;
				return;
			}

			// 读取图像原始数据
			size_t read_size = fread(buff, 1, bufferSize, fp);
			fclose(fp);

			if (read_size != bufferSize)
			{
				free(buff);
				load_valid_image = false;
				return;
			}

			// 构建 OpenCV 图像矩阵
			if (imag_infos.mulf == 1)
			{
				cv_mat = cv::Mat(imag_infos.height, imag_infos.width, CV_8UC1, buff).clone(); // 灰度图
			}
			else if (imag_infos.mulf == 3)
			{
				cv_mat = cv::Mat(imag_infos.height, imag_infos.width, CV_8UC3, buff).clone(); // RGB图
				cv::cvtColor(cv_mat, cv_mat, cv::COLOR_BGR2GRAY); // 转灰度
			}
			else
			{
				free(buff);
				load_valid_image = false;
				return;
			}

			free(buff);

			// 高斯模糊（使用类成员 DIC_P）
			if (DIC_P.gaussion_R > 0)
			{
				cv::GaussianBlur(cv_mat, cv_mat, cv::Size(DIC_P.gaussion_R * 2 + 1, DIC_P.gaussion_R * 2 + 1), 0);
			}

			// 初始化类成员（与 load() 一致）
			this->file_path = file_path;
			width = cv_mat.cols;
			height = cv_mat.rows;
			eg_mat.resize(height, width);
			eg_mat_fft.resize(height, width);
			need_stop = false;
			cv::cv2eigen(cv_mat, eg_mat);
			mask_mat = Image2D_Mask(width, height);
			mask_mat_ref = Image2D_Mask(width, height);

			load_valid_image = true;
		}
		catch (const std::exception&)
		{
			fclose(fp);
			load_valid_image = false;
		}
	}
	void Image2D::load(std::string file_path, DIC_Params Dp)
	{
		imag_info = Image_Struct();
		cv_mat = cv::imread(file_path, cv::IMREAD_GRAYSCALE);
		if (!cv_mat.data)
		{
			load_valid_image = false;
			return;
		}
		if (Dp.gaussion_R > 0)
		{
			cv::GaussianBlur(cv_mat, cv_mat, cv::Size(Dp.gaussion_R * 2 + 1, Dp.gaussion_R * 2 + 1), 0);
		}
		this->file_path = file_path;
		width = cv_mat.cols;
		height = cv_mat.rows;
		eg_mat.resize(height, width);
		eg_mat_fft.resize(height, width);
		need_stop = false;
		cv::cv2eigen(cv_mat, eg_mat);
		mask_mat = Image2D_Mask(width, height);
		mask_mat_ref = Image2D_Mask(width, height);
		DIC_P = Dp;
		load_valid_image = true;
	}
	void Image2D::load(std::string file_path)
	{
		imag_info = Image_Struct();
		cv_mat = cv::imread(file_path, cv::IMREAD_GRAYSCALE);
		if (!cv_mat.data)
		{
			load_valid_image = false;
			return;
		}
		if (DIC_P.gaussion_R > 0)
		{
			cv::GaussianBlur(cv_mat, cv_mat, cv::Size(DIC_P.gaussion_R * 2 + 1, DIC_P.gaussion_R * 2 + 1), 0);
		}
		this->file_path = file_path;
		width = cv_mat.cols;
		height = cv_mat.rows;
		eg_mat.resize(height, width);
		eg_mat_fft.resize(height, width);
		need_stop = false;
		cv::cv2eigen(cv_mat, eg_mat);
		mask_mat = Image2D_Mask(width, height);
		mask_mat_ref = Image2D_Mask(width, height);
		load_valid_image = true;
	}
	void convert_u8_to_f32_tbb_simd_best(const cv::Mat& src, cv::Mat& dst)
	{
		CV_Assert(src.type() == CV_8UC1);

		dst.create(src.size(), CV_32FC1);
		const int rows = src.rows;
		const int cols = src.cols;
		const int total = rows * cols;

		const uint8_t* src_ptr = src.ptr<uint8_t>(0);
		float* dst_ptr = dst.ptr<float>(0);

		constexpr int simd_width = 32; // 一次处理32个uint8
		constexpr int step = simd_width;

		// 检查对齐
		bool aligned = ((reinterpret_cast<uintptr_t>(src_ptr) % 32 == 0) &&
			(reinterpret_cast<uintptr_t>(dst_ptr) % 32 == 0));

		// 限制 TBB 线程数为 4
		tbb::global_control gc(tbb::global_control::max_allowed_parallelism, 4);

		// 二维分块以提升缓存命中率
		tbb::parallel_for(tbb::blocked_range2d<int>(0, rows, 64, 0, cols, 512),
			[&](const tbb::blocked_range2d<int>& range)
			{
				for (int r = range.rows().begin(); r < range.rows().end(); ++r)
				{
					const uint8_t* src_row = src_ptr + r * cols;
					float* dst_row = dst_ptr + r * cols;

					for (int c = range.cols().begin(); c < range.cols().end(); c += step)
					{
						int remain = std::min(step, cols - c);

						if (remain >= step)
						{
							_mm_prefetch((const char*)(src_row + c + 512), _MM_HINT_T0);

							// 加载两个128位块（每个16字节，16个u8）
							__m128i bytes0, bytes1;
							if (aligned) {
								bytes0 = _mm_load_si128((__m128i const*)(src_row + c));
								bytes1 = _mm_load_si128((__m128i const*)(src_row + c + 16));
							}
							else {
								bytes0 = _mm_loadu_si128((__m128i const*)(src_row + c));
								bytes1 = _mm_loadu_si128((__m128i const*)(src_row + c + 16));
							}

							// 低16字节（16个u8） → 32位整数
							__m256i lo16_0 = _mm256_cvtepu8_epi16(bytes0);
							__m256i lo16_1 = _mm256_cvtepu8_epi16(bytes1);

							// 拆分为更小的块后再转为float
							__m256i lo32_0 = _mm256_cvtepu16_epi32(_mm256_castsi256_si128(lo16_0));
							__m256i hi32_0 = _mm256_cvtepu16_epi32(_mm256_extracti128_si256(lo16_0, 1));
							__m256i lo32_1 = _mm256_cvtepu16_epi32(_mm256_castsi256_si128(lo16_1));
							__m256i hi32_1 = _mm256_cvtepu16_epi32(_mm256_extracti128_si256(lo16_1, 1));

							// 转为 float 并存储
							if (aligned) {
								_mm256_store_ps(dst_row + c + 0, _mm256_cvtepi32_ps(lo32_0));
								_mm256_store_ps(dst_row + c + 8, _mm256_cvtepi32_ps(hi32_0));
								_mm256_store_ps(dst_row + c + 16, _mm256_cvtepi32_ps(lo32_1));
								_mm256_store_ps(dst_row + c + 24, _mm256_cvtepi32_ps(hi32_1));
							}
							else {
								_mm256_storeu_ps(dst_row + c + 0, _mm256_cvtepi32_ps(lo32_0));
								_mm256_storeu_ps(dst_row + c + 8, _mm256_cvtepi32_ps(hi32_0));
								_mm256_storeu_ps(dst_row + c + 16, _mm256_cvtepi32_ps(lo32_1));
								_mm256_storeu_ps(dst_row + c + 24, _mm256_cvtepi32_ps(hi32_1));
							}
						}
						else
						{
							// 处理剩余像素
							for (int j = 0; j < remain; ++j)
								dst_row[c + j] = static_cast<float>(src_row[c + j]);
						}
					}
				}
			});
	}
	void Image2D::load(std::shared_ptr<unsigned char> data_ptr, int width, int height, Image_Struct imag_infos)
	{

		// ===== 1️⃣ 拷贝参数 =====
		this->width = width;
		this->height = height;
		this->imag_info = imag_infos;
		this->load_valid_image = false;

		if (!data_ptr || width <= 0 || height <= 0) {
			this->load_valid_image = false;
			return;
		}
		cv::Mat img(height, width, CV_8UC1, data_ptr.get());
		cv::Mat cloned = img.clone();
		convert_u8_to_f32_tbb_simd_best(cloned.t(), cv_mat_float);

		if (DIC_P.gaussion_R > 0) {
			cv::GaussianBlur(cv_mat_float, cv_mat_float,
				cv::Size(DIC_P.gaussion_R * 2 + 1, DIC_P.gaussion_R * 2 + 1), 0);
		}
		Eigen::Map<Eigen::MatrixXf> temp_eg_mat(
			(float*)cv_mat_float.data,
			cv_mat_float.cols,
			cv_mat_float.rows
		);

		Eigen::MatrixXf temp_fft(height, width);

		this->cv_mat_float = std::move(cv_mat_float);
		this->cv_mat = std::move(cloned);
		this->eg_mat = std::move(temp_eg_mat);
		this->eg_mat_fft = std::move(temp_fft);
		this->file_path.clear();
		this->need_stop = false;
		this->load_valid_image = true;

	}
	void Image2D::SetDICparam(DIC_Params dp)
	{
		DIC_P = dp;
	}

	DIC_Params Image2D::GetDICparam()
	{
		return DIC_P;
	}
	void Image2D::SetMask(Image2D_Mask mask_ref, Image2D_Mask mask)
	{
		mask_mat_ref = mask_ref;
		mask_mat = mask;
	}

	bool Image2D::perform_interpcoef_for_ref()
	{
		finished_inter = false;
		if (!load_valid_image)
		{
			return false;
		}
		if (interpcoef_mat.eg_mat != nullptr)
		{
			interpcoef_mat.Reset_InterpCoef(width, height);
		}
		else
		{
			interpcoef_mat.Set(width, height);
		}
		if (!DIC_P.used_gpu)
		{
			get_fft_ipp(&eg_mat, &eg_mat_fft);
			tbb::parallel_for(int(2), int(eg_mat.rows() - 3), [&](int pp) {
				for (int qq = 2; qq < (eg_mat.cols() - 3); ++qq) {
					if (need_stop)
					{
						return;
					}
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 0) = 0.00006944444444444444 * eg_mat_fft(pp - 2, qq - 2) + 0.001805555555555556 * eg_mat_fft(pp - 1, qq - 2) + 0.001805555555555556 * eg_mat_fft(pp + 2, qq - 1) + 0.004583333333333333 * eg_mat_fft(pp - 2, qq) + 0.1191666666666667 * eg_mat_fft(pp - 1, qq) + 0.3025 * eg_mat_fft(pp, qq) + 0.1191666666666667 * eg_mat_fft(pp + 1, qq) + 0.004583333333333333 * eg_mat_fft(pp + 2, qq) + 0.001805555555555556 * eg_mat_fft(pp - 2, qq + 1) + 0.04694444444444444 * eg_mat_fft(pp - 1, qq + 1) + 0.004583333333333333 * eg_mat_fft(pp, qq - 2) + 0.1191666666666667 * eg_mat_fft(pp, qq + 1) + 0.04694444444444444 * eg_mat_fft(pp + 1, qq + 1) + 0.001805555555555556 * eg_mat_fft(pp + 2, qq + 1) + 0.00006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.001805555555555556 * eg_mat_fft(pp - 1, qq + 2) + 0.004583333333333333 * eg_mat_fft(pp, qq + 2) + 0.001805555555555556 * eg_mat_fft(pp + 1, qq + 2) + 0.00006944444444444444 * eg_mat_fft(pp + 2, qq + 2) + 0.001805555555555556 * eg_mat_fft(pp + 1, qq - 2) + 0.00006944444444444444 * eg_mat_fft(pp + 2, qq - 2) + 0.001805555555555556 * eg_mat_fft(pp - 2, qq - 1) + 0.04694444444444444 * eg_mat_fft(pp - 1, qq - 1) + 0.1191666666666667 * eg_mat_fft(pp, qq - 1) + 0.04694444444444444 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 0) = 0.009027777777777778 * eg_mat_fft(pp + 2, qq - 1) - 0.003472222222222222 * eg_mat_fft(pp - 1, qq - 2) - 0.0003472222222222222 * eg_mat_fft(pp - 2, qq - 2) - 0.02291666666666667 * eg_mat_fft(pp - 2, qq) - 0.2291666666666667 * eg_mat_fft(pp - 1, qq) + 0.2291666666666667 * eg_mat_fft(pp + 1, qq) + 0.02291666666666667 * eg_mat_fft(pp + 2, qq) - 0.009027777777777778 * eg_mat_fft(pp - 2, qq + 1) - 0.09027777777777778 * eg_mat_fft(pp - 1, qq + 1) + 0.09027777777777778 * eg_mat_fft(pp + 1, qq + 1) + 0.009027777777777778 * eg_mat_fft(pp + 2, qq + 1) - 0.0003472222222222222 * eg_mat_fft(pp - 2, qq + 2) - 0.003472222222222222 * eg_mat_fft(pp - 1, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 1, qq + 2) + 0.0003472222222222222 * eg_mat_fft(pp + 2, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 1, qq - 2) + 0.0003472222222222222 * eg_mat_fft(pp + 2, qq - 2) - 0.009027777777777778 * eg_mat_fft(pp - 2, qq - 1) - 0.09027777777777778 * eg_mat_fft(pp - 1, qq - 1) + 0.09027777777777778 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(2, 0) = 0.0006944444444444444 * eg_mat_fft(pp - 2, qq - 2) + 0.001388888888888889 * eg_mat_fft(pp - 1, qq - 2) + 0.01805555555555556 * eg_mat_fft(pp + 2, qq - 1) + 0.04583333333333333 * eg_mat_fft(pp - 2, qq) + 0.09166666666666667 * eg_mat_fft(pp - 1, qq) - 0.275 * eg_mat_fft(pp, qq) + 0.09166666666666667 * eg_mat_fft(pp + 1, qq) + 0.04583333333333333 * eg_mat_fft(pp + 2, qq) + 0.01805555555555556 * eg_mat_fft(pp - 2, qq + 1) + 0.03611111111111111 * eg_mat_fft(pp - 1, qq + 1) - 0.004166666666666667 * eg_mat_fft(pp, qq - 2) - 0.1083333333333333 * eg_mat_fft(pp, qq + 1) + 0.03611111111111111 * eg_mat_fft(pp + 1, qq + 1) + 0.01805555555555556 * eg_mat_fft(pp + 2, qq + 1) + 0.0006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.001388888888888889 * eg_mat_fft(pp - 1, qq + 2) - 0.004166666666666667 * eg_mat_fft(pp, qq + 2) + 0.001388888888888889 * eg_mat_fft(pp + 1, qq + 2) + 0.0006944444444444444 * eg_mat_fft(pp + 2, qq + 2) + 0.001388888888888889 * eg_mat_fft(pp + 1, qq - 2) + 0.0006944444444444444 * eg_mat_fft(pp + 2, qq - 2) + 0.01805555555555556 * eg_mat_fft(pp - 2, qq - 1) + 0.03611111111111111 * eg_mat_fft(pp - 1, qq - 1) - 0.1083333333333333 * eg_mat_fft(pp, qq - 1) + 0.03611111111111111 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(3, 0) = 0.001388888888888889 * eg_mat_fft(pp - 1, qq - 2) - 0.0006944444444444444 * eg_mat_fft(pp - 2, qq - 2) + 0.01805555555555556 * eg_mat_fft(pp + 2, qq - 1) - 0.04583333333333333 * eg_mat_fft(pp - 2, qq) + 0.09166666666666667 * eg_mat_fft(pp - 1, qq) - 0.09166666666666667 * eg_mat_fft(pp + 1, qq) + 0.04583333333333333 * eg_mat_fft(pp + 2, qq) - 0.01805555555555556 * eg_mat_fft(pp - 2, qq + 1) + 0.03611111111111111 * eg_mat_fft(pp - 1, qq + 1) - 0.03611111111111111 * eg_mat_fft(pp + 1, qq + 1) + 0.01805555555555556 * eg_mat_fft(pp + 2, qq + 1) - 0.0006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.001388888888888889 * eg_mat_fft(pp - 1, qq + 2) - 0.001388888888888889 * eg_mat_fft(pp + 1, qq + 2) + 0.0006944444444444444 * eg_mat_fft(pp + 2, qq + 2) - 0.001388888888888889 * eg_mat_fft(pp + 1, qq - 2) + 0.0006944444444444444 * eg_mat_fft(pp + 2, qq - 2) - 0.01805555555555556 * eg_mat_fft(pp - 2, qq - 1) + 0.03611111111111111 * eg_mat_fft(pp - 1, qq - 1) - 0.03611111111111111 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(4, 0) = 0.0003472222222222222 * eg_mat_fft(pp - 2, qq - 2) - 0.001388888888888889 * eg_mat_fft(pp - 1, qq - 2) + 0.009027777777777778 * eg_mat_fft(pp + 2, qq - 1) + 0.02291666666666667 * eg_mat_fft(pp - 2, qq) - 0.09166666666666667 * eg_mat_fft(pp - 1, qq) + 0.1375 * eg_mat_fft(pp, qq) - 0.09166666666666667 * eg_mat_fft(pp + 1, qq) + 0.02291666666666667 * eg_mat_fft(pp + 2, qq) + 0.009027777777777778 * eg_mat_fft(pp - 2, qq + 1) - 0.03611111111111111 * eg_mat_fft(pp - 1, qq + 1) + 0.002083333333333333 * eg_mat_fft(pp, qq - 2) + 0.05416666666666667 * eg_mat_fft(pp, qq + 1) - 0.03611111111111111 * eg_mat_fft(pp + 1, qq + 1) + 0.009027777777777778 * eg_mat_fft(pp + 2, qq + 1) + 0.0003472222222222222 * eg_mat_fft(pp - 2, qq + 2) - 0.001388888888888889 * eg_mat_fft(pp - 1, qq + 2) + 0.002083333333333333 * eg_mat_fft(pp, qq + 2) - 0.001388888888888889 * eg_mat_fft(pp + 1, qq + 2) + 0.0003472222222222222 * eg_mat_fft(pp + 2, qq + 2) - 0.001388888888888889 * eg_mat_fft(pp + 1, qq - 2) + 0.0003472222222222222 * eg_mat_fft(pp + 2, qq - 2) + 0.009027777777777778 * eg_mat_fft(pp - 2, qq - 1) - 0.03611111111111111 * eg_mat_fft(pp - 1, qq - 1) + 0.05416666666666667 * eg_mat_fft(pp, qq - 1) - 0.03611111111111111 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(5, 0) = 0.0003472222222222222 * eg_mat_fft(pp - 1, qq - 2) - 0.00006944444444444444 * eg_mat_fft(pp - 2, qq - 2) - 0.009027777777777778 * eg_mat_fft(pp + 2, qq - 1) + 0.001805555555555556 * eg_mat_fft(pp + 3, qq - 1) - 0.004583333333333333 * eg_mat_fft(pp - 2, qq) + 0.02291666666666667 * eg_mat_fft(pp - 1, qq) - 0.04583333333333333 * eg_mat_fft(pp, qq) + 0.04583333333333333 * eg_mat_fft(pp + 1, qq) - 0.02291666666666667 * eg_mat_fft(pp + 2, qq) + 0.004583333333333333 * eg_mat_fft(pp + 3, qq) - 0.001805555555555556 * eg_mat_fft(pp - 2, qq + 1) + 0.009027777777777778 * eg_mat_fft(pp - 1, qq + 1) - 0.0006944444444444444 * eg_mat_fft(pp, qq - 2) - 0.01805555555555556 * eg_mat_fft(pp, qq + 1) + 0.01805555555555556 * eg_mat_fft(pp + 1, qq + 1) - 0.009027777777777778 * eg_mat_fft(pp + 2, qq + 1) + 0.001805555555555556 * eg_mat_fft(pp + 3, qq + 1) - 0.00006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.0003472222222222222 * eg_mat_fft(pp - 1, qq + 2) - 0.0006944444444444444 * eg_mat_fft(pp, qq + 2) + 0.0006944444444444444 * eg_mat_fft(pp + 1, qq + 2) - 0.0003472222222222222 * eg_mat_fft(pp + 2, qq + 2) + 0.00006944444444444444 * eg_mat_fft(pp + 3, qq + 2) + 0.0006944444444444444 * eg_mat_fft(pp + 1, qq - 2) - 0.0003472222222222222 * eg_mat_fft(pp + 2, qq - 2) + 0.00006944444444444444 * eg_mat_fft(pp + 3, qq - 2) - 0.001805555555555556 * eg_mat_fft(pp - 2, qq - 1) + 0.009027777777777778 * eg_mat_fft(pp - 1, qq - 1) - 0.01805555555555556 * eg_mat_fft(pp, qq - 1) + 0.01805555555555556 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 1) = 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 1) - 0.009027777777777778 * eg_mat_fft(pp - 1, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 1) - 0.0003472222222222222 * eg_mat_fft(pp - 2, qq - 2) + 0.09027777777777778 * eg_mat_fft(pp - 1, qq + 1) - 0.02291666666666667 * eg_mat_fft(pp, qq - 2) + 0.2291666666666667 * eg_mat_fft(pp, qq + 1) + 0.09027777777777778 * eg_mat_fft(pp + 1, qq + 1) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 1) + 0.0003472222222222222 * eg_mat_fft(pp - 2, qq + 2) + 0.009027777777777778 * eg_mat_fft(pp - 1, qq + 2) + 0.02291666666666667 * eg_mat_fft(pp, qq + 2) + 0.009027777777777778 * eg_mat_fft(pp + 1, qq + 2) + 0.0003472222222222222 * eg_mat_fft(pp + 2, qq + 2) - 0.009027777777777778 * eg_mat_fft(pp + 1, qq - 2) - 0.0003472222222222222 * eg_mat_fft(pp + 2, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 1) - 0.09027777777777778 * eg_mat_fft(pp - 1, qq - 1) - 0.2291666666666667 * eg_mat_fft(pp, qq - 1) - 0.09027777777777778 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 1) = 0.001736111111111111 * eg_mat_fft(pp - 2, qq - 2) + 0.01736111111111111 * eg_mat_fft(pp - 1, qq - 2) - 0.01736111111111111 * eg_mat_fft(pp + 2, qq - 1) - 0.01736111111111111 * eg_mat_fft(pp - 2, qq + 1) - 0.1736111111111111 * eg_mat_fft(pp - 1, qq + 1) + 0.1736111111111111 * eg_mat_fft(pp + 1, qq + 1) + 0.01736111111111111 * eg_mat_fft(pp + 2, qq + 1) - 0.001736111111111111 * eg_mat_fft(pp - 2, qq + 2) - 0.01736111111111111 * eg_mat_fft(pp - 1, qq + 2) + 0.01736111111111111 * eg_mat_fft(pp + 1, qq + 2) + 0.001736111111111111 * eg_mat_fft(pp + 2, qq + 2) - 0.01736111111111111 * eg_mat_fft(pp + 1, qq - 2) - 0.001736111111111111 * eg_mat_fft(pp + 2, qq - 2) + 0.01736111111111111 * eg_mat_fft(pp - 2, qq - 1) + 0.1736111111111111 * eg_mat_fft(pp - 1, qq - 1) - 0.1736111111111111 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(2, 1) = 0.03472222222222222 * eg_mat_fft(pp - 2, qq + 1) - 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 2) - 0.03472222222222222 * eg_mat_fft(pp + 2, qq - 1) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 2) + 0.06944444444444444 * eg_mat_fft(pp - 1, qq + 1) + 0.02083333333333333 * eg_mat_fft(pp, qq - 2) - 0.2083333333333333 * eg_mat_fft(pp, qq + 1) + 0.06944444444444444 * eg_mat_fft(pp + 1, qq + 1) + 0.03472222222222222 * eg_mat_fft(pp + 2, qq + 1) + 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 2) - 0.02083333333333333 * eg_mat_fft(pp, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 2) - 0.03472222222222222 * eg_mat_fft(pp - 2, qq - 1) - 0.06944444444444444 * eg_mat_fft(pp - 1, qq - 1) + 0.2083333333333333 * eg_mat_fft(pp, qq - 1) - 0.06944444444444444 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(3, 1) = 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 2) - 0.03472222222222222 * eg_mat_fft(pp + 2, qq - 1) - 0.03472222222222222 * eg_mat_fft(pp - 2, qq + 1) + 0.06944444444444444 * eg_mat_fft(pp - 1, qq + 1) - 0.06944444444444444 * eg_mat_fft(pp + 1, qq + 1) + 0.03472222222222222 * eg_mat_fft(pp + 2, qq + 1) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 2) + 0.03472222222222222 * eg_mat_fft(pp - 2, qq - 1) - 0.06944444444444444 * eg_mat_fft(pp - 1, qq - 1) + 0.06944444444444444 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(4, 1) = 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 2) - 0.001736111111111111 * eg_mat_fft(pp - 2, qq - 2) - 0.01736111111111111 * eg_mat_fft(pp + 2, qq - 1) + 0.01736111111111111 * eg_mat_fft(pp - 2, qq + 1) - 0.06944444444444444 * eg_mat_fft(pp - 1, qq + 1) - 0.01041666666666667 * eg_mat_fft(pp, qq - 2) + 0.1041666666666667 * eg_mat_fft(pp, qq + 1) - 0.06944444444444444 * eg_mat_fft(pp + 1, qq + 1) + 0.01736111111111111 * eg_mat_fft(pp + 2, qq + 1) + 0.001736111111111111 * eg_mat_fft(pp - 2, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 2) + 0.01041666666666667 * eg_mat_fft(pp, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 2) + 0.001736111111111111 * eg_mat_fft(pp + 2, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq - 2) - 0.001736111111111111 * eg_mat_fft(pp + 2, qq - 2) - 0.01736111111111111 * eg_mat_fft(pp - 2, qq - 1) + 0.06944444444444444 * eg_mat_fft(pp - 1, qq - 1) - 0.1041666666666667 * eg_mat_fft(pp, qq - 1) + 0.06944444444444444 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(5, 1) = 0.0003472222222222222 * eg_mat_fft(pp - 2, qq - 2) - 0.001736111111111111 * eg_mat_fft(pp - 1, qq - 2) + 0.01736111111111111 * eg_mat_fft(pp + 2, qq - 1) - 0.003472222222222222 * eg_mat_fft(pp + 3, qq - 1) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 1) + 0.01736111111111111 * eg_mat_fft(pp - 1, qq + 1) + 0.003472222222222222 * eg_mat_fft(pp, qq - 2) - 0.03472222222222222 * eg_mat_fft(pp, qq + 1) + 0.03472222222222222 * eg_mat_fft(pp + 1, qq + 1) - 0.01736111111111111 * eg_mat_fft(pp + 2, qq + 1) + 0.003472222222222222 * eg_mat_fft(pp + 3, qq + 1) - 0.0003472222222222222 * eg_mat_fft(pp - 2, qq + 2) + 0.001736111111111111 * eg_mat_fft(pp - 1, qq + 2) - 0.003472222222222222 * eg_mat_fft(pp, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 1, qq + 2) - 0.001736111111111111 * eg_mat_fft(pp + 2, qq + 2) + 0.0003472222222222222 * eg_mat_fft(pp + 3, qq + 2) - 0.003472222222222222 * eg_mat_fft(pp + 1, qq - 2) + 0.001736111111111111 * eg_mat_fft(pp + 2, qq - 2) - 0.0003472222222222222 * eg_mat_fft(pp + 3, qq - 2) + 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 1) - 0.01736111111111111 * eg_mat_fft(pp - 1, qq - 1) + 0.03472222222222222 * eg_mat_fft(pp, qq - 1) - 0.03472222222222222 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 2) = 0.0006944444444444444 * eg_mat_fft(pp - 2, qq - 2) + 0.01805555555555556 * eg_mat_fft(pp - 1, qq - 2) + 0.001388888888888889 * eg_mat_fft(pp + 2, qq - 1) - 0.004166666666666667 * eg_mat_fft(pp - 2, qq) - 0.1083333333333333 * eg_mat_fft(pp - 1, qq) - 0.275 * eg_mat_fft(pp, qq) - 0.1083333333333333 * eg_mat_fft(pp + 1, qq) - 0.004166666666666667 * eg_mat_fft(pp + 2, qq) + 0.001388888888888889 * eg_mat_fft(pp - 2, qq + 1) + 0.03611111111111111 * eg_mat_fft(pp - 1, qq + 1) + 0.04583333333333333 * eg_mat_fft(pp, qq - 2) + 0.09166666666666667 * eg_mat_fft(pp, qq + 1) + 0.03611111111111111 * eg_mat_fft(pp + 1, qq + 1) + 0.001388888888888889 * eg_mat_fft(pp + 2, qq + 1) + 0.0006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.01805555555555556 * eg_mat_fft(pp - 1, qq + 2) + 0.04583333333333333 * eg_mat_fft(pp, qq + 2) + 0.01805555555555556 * eg_mat_fft(pp + 1, qq + 2) + 0.0006944444444444444 * eg_mat_fft(pp + 2, qq + 2) + 0.01805555555555556 * eg_mat_fft(pp + 1, qq - 2) + 0.0006944444444444444 * eg_mat_fft(pp + 2, qq - 2) + 0.001388888888888889 * eg_mat_fft(pp - 2, qq - 1) + 0.03611111111111111 * eg_mat_fft(pp - 1, qq - 1) + 0.09166666666666667 * eg_mat_fft(pp, qq - 1) + 0.03611111111111111 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 2) = 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 1) - 0.03472222222222222 * eg_mat_fft(pp - 1, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 2) + 0.02083333333333333 * eg_mat_fft(pp - 2, qq) + 0.2083333333333333 * eg_mat_fft(pp - 1, qq) - 0.2083333333333333 * eg_mat_fft(pp + 1, qq) - 0.02083333333333333 * eg_mat_fft(pp + 2, qq) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 1) - 0.06944444444444444 * eg_mat_fft(pp - 1, qq + 1) + 0.06944444444444444 * eg_mat_fft(pp + 1, qq + 1) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 1) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 2) - 0.03472222222222222 * eg_mat_fft(pp - 1, qq + 2) + 0.03472222222222222 * eg_mat_fft(pp + 1, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) + 0.03472222222222222 * eg_mat_fft(pp + 1, qq - 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq - 1) - 0.06944444444444444 * eg_mat_fft(pp - 1, qq - 1) + 0.06944444444444444 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(2, 2) = 0.006944444444444444 * eg_mat_fft(pp - 2, qq - 2) + 0.01388888888888889 * eg_mat_fft(pp - 1, qq - 2) + 0.01388888888888889 * eg_mat_fft(pp + 2, qq - 1) - 0.04166666666666667 * eg_mat_fft(pp - 2, qq) - 0.08333333333333333 * eg_mat_fft(pp - 1, qq) + 0.25 * eg_mat_fft(pp, qq) - 0.08333333333333333 * eg_mat_fft(pp + 1, qq) - 0.04166666666666667 * eg_mat_fft(pp + 2, qq) + 0.01388888888888889 * eg_mat_fft(pp - 2, qq + 1) + 0.02777777777777778 * eg_mat_fft(pp - 1, qq + 1) - 0.04166666666666667 * eg_mat_fft(pp, qq - 2) - 0.08333333333333333 * eg_mat_fft(pp, qq + 1) + 0.02777777777777778 * eg_mat_fft(pp + 1, qq + 1) + 0.01388888888888889 * eg_mat_fft(pp + 2, qq + 1) + 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.01388888888888889 * eg_mat_fft(pp - 1, qq + 2) - 0.04166666666666667 * eg_mat_fft(pp, qq + 2) + 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 2) + 0.01388888888888889 * eg_mat_fft(pp + 1, qq - 2) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 2) + 0.01388888888888889 * eg_mat_fft(pp - 2, qq - 1) + 0.02777777777777778 * eg_mat_fft(pp - 1, qq - 1) - 0.08333333333333333 * eg_mat_fft(pp, qq - 1) + 0.02777777777777778 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(3, 2) = 0.01388888888888889 * eg_mat_fft(pp - 1, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq - 2) + 0.01388888888888889 * eg_mat_fft(pp + 2, qq - 1) + 0.04166666666666667 * eg_mat_fft(pp - 2, qq) - 0.08333333333333333 * eg_mat_fft(pp - 1, qq) + 0.08333333333333333 * eg_mat_fft(pp + 1, qq) - 0.04166666666666667 * eg_mat_fft(pp + 2, qq) - 0.01388888888888889 * eg_mat_fft(pp - 2, qq + 1) + 0.02777777777777778 * eg_mat_fft(pp - 1, qq + 1) - 0.02777777777777778 * eg_mat_fft(pp + 1, qq + 1) + 0.01388888888888889 * eg_mat_fft(pp + 2, qq + 1) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.01388888888888889 * eg_mat_fft(pp - 1, qq + 2) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 2) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq - 2) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 2) - 0.01388888888888889 * eg_mat_fft(pp - 2, qq - 1) + 0.02777777777777778 * eg_mat_fft(pp - 1, qq - 1) - 0.02777777777777778 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(4, 2) = 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 2) - 0.01388888888888889 * eg_mat_fft(pp - 1, qq - 2) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 1) - 0.02083333333333333 * eg_mat_fft(pp - 2, qq) + 0.08333333333333333 * eg_mat_fft(pp - 1, qq) - 0.125 * eg_mat_fft(pp, qq) + 0.08333333333333333 * eg_mat_fft(pp + 1, qq) - 0.02083333333333333 * eg_mat_fft(pp + 2, qq) + 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 1) - 0.02777777777777778 * eg_mat_fft(pp - 1, qq + 1) + 0.02083333333333333 * eg_mat_fft(pp, qq - 2) + 0.04166666666666667 * eg_mat_fft(pp, qq + 1) - 0.02777777777777778 * eg_mat_fft(pp + 1, qq + 1) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 1) + 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 2) - 0.01388888888888889 * eg_mat_fft(pp - 1, qq + 2) + 0.02083333333333333 * eg_mat_fft(pp, qq + 2) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq - 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 2) + 0.006944444444444444 * eg_mat_fft(pp - 2, qq - 1) - 0.02777777777777778 * eg_mat_fft(pp - 1, qq - 1) + 0.04166666666666667 * eg_mat_fft(pp, qq - 1) - 0.02777777777777778 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(5, 2) = 0.003472222222222222 * eg_mat_fft(pp - 1, qq - 2) - 0.0006944444444444444 * eg_mat_fft(pp - 2, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 1) + 0.001388888888888889 * eg_mat_fft(pp + 3, qq - 1) + 0.004166666666666667 * eg_mat_fft(pp - 2, qq) - 0.02083333333333333 * eg_mat_fft(pp - 1, qq) + 0.04166666666666667 * eg_mat_fft(pp, qq) - 0.04166666666666667 * eg_mat_fft(pp + 1, qq) + 0.02083333333333333 * eg_mat_fft(pp + 2, qq) - 0.004166666666666667 * eg_mat_fft(pp + 3, qq) - 0.001388888888888889 * eg_mat_fft(pp - 2, qq + 1) + 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 1) - 0.006944444444444444 * eg_mat_fft(pp, qq - 2) - 0.01388888888888889 * eg_mat_fft(pp, qq + 1) + 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 1) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 1) + 0.001388888888888889 * eg_mat_fft(pp + 3, qq + 1) - 0.0006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp - 1, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 2) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) + 0.0006944444444444444 * eg_mat_fft(pp + 3, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 2) + 0.0006944444444444444 * eg_mat_fft(pp + 3, qq - 2) - 0.001388888888888889 * eg_mat_fft(pp - 2, qq - 1) + 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 1) - 0.01388888888888889 * eg_mat_fft(pp, qq - 1) + 0.01388888888888889 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 3) = 0.001388888888888889 * eg_mat_fft(pp + 2, qq - 1) - 0.01805555555555556 * eg_mat_fft(pp - 1, qq - 2) - 0.0006944444444444444 * eg_mat_fft(pp - 2, qq - 2) - 0.001388888888888889 * eg_mat_fft(pp - 2, qq + 1) - 0.03611111111111111 * eg_mat_fft(pp - 1, qq + 1) - 0.04583333333333333 * eg_mat_fft(pp, qq - 2) - 0.09166666666666667 * eg_mat_fft(pp, qq + 1) - 0.03611111111111111 * eg_mat_fft(pp + 1, qq + 1) - 0.001388888888888889 * eg_mat_fft(pp + 2, qq + 1) + 0.0006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.01805555555555556 * eg_mat_fft(pp - 1, qq + 2) + 0.04583333333333333 * eg_mat_fft(pp, qq + 2) + 0.01805555555555556 * eg_mat_fft(pp + 1, qq + 2) + 0.0006944444444444444 * eg_mat_fft(pp + 2, qq + 2) - 0.01805555555555556 * eg_mat_fft(pp + 1, qq - 2) - 0.0006944444444444444 * eg_mat_fft(pp + 2, qq - 2) + 0.001388888888888889 * eg_mat_fft(pp - 2, qq - 1) + 0.03611111111111111 * eg_mat_fft(pp - 1, qq - 1) + 0.09166666666666667 * eg_mat_fft(pp, qq - 1) + 0.03611111111111111 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 3) = 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 2) + 0.03472222222222222 * eg_mat_fft(pp - 1, qq - 2) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 1) + 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 1) + 0.06944444444444444 * eg_mat_fft(pp - 1, qq + 1) - 0.06944444444444444 * eg_mat_fft(pp + 1, qq + 1) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 1) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 2) - 0.03472222222222222 * eg_mat_fft(pp - 1, qq + 2) + 0.03472222222222222 * eg_mat_fft(pp + 1, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) - 0.03472222222222222 * eg_mat_fft(pp + 1, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq - 1) - 0.06944444444444444 * eg_mat_fft(pp - 1, qq - 1) + 0.06944444444444444 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(2, 3) = 0.01388888888888889 * eg_mat_fft(pp + 2, qq - 1) - 0.01388888888888889 * eg_mat_fft(pp - 1, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq - 2) - 0.01388888888888889 * eg_mat_fft(pp - 2, qq + 1) - 0.02777777777777778 * eg_mat_fft(pp - 1, qq + 1) + 0.04166666666666667 * eg_mat_fft(pp, qq - 2) + 0.08333333333333333 * eg_mat_fft(pp, qq + 1) - 0.02777777777777778 * eg_mat_fft(pp + 1, qq + 1) - 0.01388888888888889 * eg_mat_fft(pp + 2, qq + 1) + 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.01388888888888889 * eg_mat_fft(pp - 1, qq + 2) - 0.04166666666666667 * eg_mat_fft(pp, qq + 2) + 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 2) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 2) + 0.01388888888888889 * eg_mat_fft(pp - 2, qq - 1) + 0.02777777777777778 * eg_mat_fft(pp - 1, qq - 1) - 0.08333333333333333 * eg_mat_fft(pp, qq - 1) + 0.02777777777777778 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(3, 3) = 0.006944444444444444 * eg_mat_fft(pp - 2, qq - 2) - 0.01388888888888889 * eg_mat_fft(pp - 1, qq - 2) + 0.01388888888888889 * eg_mat_fft(pp + 2, qq - 1) + 0.01388888888888889 * eg_mat_fft(pp - 2, qq + 1) - 0.02777777777777778 * eg_mat_fft(pp - 1, qq + 1) + 0.02777777777777778 * eg_mat_fft(pp + 1, qq + 1) - 0.01388888888888889 * eg_mat_fft(pp + 2, qq + 1) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.01388888888888889 * eg_mat_fft(pp - 1, qq + 2) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 2) + 0.01388888888888889 * eg_mat_fft(pp + 1, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 2) - 0.01388888888888889 * eg_mat_fft(pp - 2, qq - 1) + 0.02777777777777778 * eg_mat_fft(pp - 1, qq - 1) - 0.02777777777777778 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(4, 3) = 0.01388888888888889 * eg_mat_fft(pp - 1, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 2) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 1) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 1) + 0.02777777777777778 * eg_mat_fft(pp - 1, qq + 1) - 0.02083333333333333 * eg_mat_fft(pp, qq - 2) - 0.04166666666666667 * eg_mat_fft(pp, qq + 1) + 0.02777777777777778 * eg_mat_fft(pp + 1, qq + 1) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 1) + 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 2) - 0.01388888888888889 * eg_mat_fft(pp - 1, qq + 2) + 0.02083333333333333 * eg_mat_fft(pp, qq + 2) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) + 0.01388888888888889 * eg_mat_fft(pp + 1, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 2) + 0.006944444444444444 * eg_mat_fft(pp - 2, qq - 1) - 0.02777777777777778 * eg_mat_fft(pp - 1, qq - 1) + 0.04166666666666667 * eg_mat_fft(pp, qq - 1) - 0.02777777777777778 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(5, 3) = 0.0006944444444444444 * eg_mat_fft(pp - 2, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp - 1, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 1) + 0.001388888888888889 * eg_mat_fft(pp + 3, qq - 1) + 0.001388888888888889 * eg_mat_fft(pp - 2, qq + 1) - 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 1) + 0.006944444444444444 * eg_mat_fft(pp, qq - 2) + 0.01388888888888889 * eg_mat_fft(pp, qq + 1) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 1) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 1) - 0.001388888888888889 * eg_mat_fft(pp + 3, qq + 1) - 0.0006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp - 1, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 2) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) + 0.0006944444444444444 * eg_mat_fft(pp + 3, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq - 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 2) - 0.0006944444444444444 * eg_mat_fft(pp + 3, qq - 2) - 0.001388888888888889 * eg_mat_fft(pp - 2, qq - 1) + 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 1) - 0.01388888888888889 * eg_mat_fft(pp, qq - 1) + 0.01388888888888889 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 4) = 0.0003472222222222222 * eg_mat_fft(pp - 2, qq - 2) + 0.009027777777777778 * eg_mat_fft(pp - 1, qq - 2) - 0.001388888888888889 * eg_mat_fft(pp + 2, qq - 1) + 0.002083333333333333 * eg_mat_fft(pp - 2, qq) + 0.05416666666666667 * eg_mat_fft(pp - 1, qq) + 0.1375 * eg_mat_fft(pp, qq) + 0.05416666666666667 * eg_mat_fft(pp + 1, qq) + 0.002083333333333333 * eg_mat_fft(pp + 2, qq) - 0.001388888888888889 * eg_mat_fft(pp - 2, qq + 1) - 0.03611111111111111 * eg_mat_fft(pp - 1, qq + 1) + 0.02291666666666667 * eg_mat_fft(pp, qq - 2) - 0.09166666666666667 * eg_mat_fft(pp, qq + 1) - 0.03611111111111111 * eg_mat_fft(pp + 1, qq + 1) - 0.001388888888888889 * eg_mat_fft(pp + 2, qq + 1) + 0.0003472222222222222 * eg_mat_fft(pp - 2, qq + 2) + 0.009027777777777778 * eg_mat_fft(pp - 1, qq + 2) + 0.02291666666666667 * eg_mat_fft(pp, qq + 2) + 0.009027777777777778 * eg_mat_fft(pp + 1, qq + 2) + 0.0003472222222222222 * eg_mat_fft(pp + 2, qq + 2) + 0.009027777777777778 * eg_mat_fft(pp + 1, qq - 2) + 0.0003472222222222222 * eg_mat_fft(pp + 2, qq - 2) - 0.001388888888888889 * eg_mat_fft(pp - 2, qq - 1) - 0.03611111111111111 * eg_mat_fft(pp - 1, qq - 1) - 0.09166666666666667 * eg_mat_fft(pp, qq - 1) - 0.03611111111111111 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 4) = 0.1041666666666667 * eg_mat_fft(pp + 1, qq) - 0.01736111111111111 * eg_mat_fft(pp - 1, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 1) - 0.01041666666666667 * eg_mat_fft(pp - 2, qq) - 0.1041666666666667 * eg_mat_fft(pp - 1, qq) - 0.001736111111111111 * eg_mat_fft(pp - 2, qq - 2) + 0.01041666666666667 * eg_mat_fft(pp + 2, qq) + 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 1) + 0.06944444444444444 * eg_mat_fft(pp - 1, qq + 1) - 0.06944444444444444 * eg_mat_fft(pp + 1, qq + 1) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 1) - 0.001736111111111111 * eg_mat_fft(pp - 2, qq + 2) - 0.01736111111111111 * eg_mat_fft(pp - 1, qq + 2) + 0.01736111111111111 * eg_mat_fft(pp + 1, qq + 2) + 0.001736111111111111 * eg_mat_fft(pp + 2, qq + 2) + 0.01736111111111111 * eg_mat_fft(pp + 1, qq - 2) + 0.001736111111111111 * eg_mat_fft(pp + 2, qq - 2) + 0.006944444444444444 * eg_mat_fft(pp - 2, qq - 1) + 0.06944444444444444 * eg_mat_fft(pp - 1, qq - 1) - 0.06944444444444444 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(2, 4) = 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 2) + 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 2) - 0.01388888888888889 * eg_mat_fft(pp + 2, qq - 1) + 0.02083333333333333 * eg_mat_fft(pp - 2, qq) + 0.04166666666666667 * eg_mat_fft(pp - 1, qq) - 0.125 * eg_mat_fft(pp, qq) + 0.04166666666666667 * eg_mat_fft(pp + 1, qq) + 0.02083333333333333 * eg_mat_fft(pp + 2, qq) - 0.01388888888888889 * eg_mat_fft(pp - 2, qq + 1) - 0.02777777777777778 * eg_mat_fft(pp - 1, qq + 1) - 0.02083333333333333 * eg_mat_fft(pp, qq - 2) + 0.08333333333333333 * eg_mat_fft(pp, qq + 1) - 0.02777777777777778 * eg_mat_fft(pp + 1, qq + 1) - 0.01388888888888889 * eg_mat_fft(pp + 2, qq + 1) + 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 2) - 0.02083333333333333 * eg_mat_fft(pp, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq - 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 2) - 0.01388888888888889 * eg_mat_fft(pp - 2, qq - 1) - 0.02777777777777778 * eg_mat_fft(pp - 1, qq - 1) + 0.08333333333333333 * eg_mat_fft(pp, qq - 1) - 0.02777777777777778 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(3, 4) = 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 2) - 0.01388888888888889 * eg_mat_fft(pp + 2, qq - 1) - 0.02083333333333333 * eg_mat_fft(pp - 2, qq) + 0.04166666666666667 * eg_mat_fft(pp - 1, qq) - 0.04166666666666667 * eg_mat_fft(pp + 1, qq) + 0.02083333333333333 * eg_mat_fft(pp + 2, qq) + 0.01388888888888889 * eg_mat_fft(pp - 2, qq + 1) - 0.02777777777777778 * eg_mat_fft(pp - 1, qq + 1) + 0.02777777777777778 * eg_mat_fft(pp + 1, qq + 1) - 0.01388888888888889 * eg_mat_fft(pp + 2, qq + 1) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq - 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 2) + 0.01388888888888889 * eg_mat_fft(pp - 2, qq - 1) - 0.02777777777777778 * eg_mat_fft(pp - 1, qq - 1) + 0.02777777777777778 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(4, 4) = 0.001736111111111111 * eg_mat_fft(pp - 2, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 1) + 0.01041666666666667 * eg_mat_fft(pp - 2, qq) - 0.04166666666666667 * eg_mat_fft(pp - 1, qq) + 0.0625 * eg_mat_fft(pp, qq) - 0.04166666666666667 * eg_mat_fft(pp + 1, qq) + 0.01041666666666667 * eg_mat_fft(pp + 2, qq) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 1) + 0.02777777777777778 * eg_mat_fft(pp - 1, qq + 1) + 0.01041666666666667 * eg_mat_fft(pp, qq - 2) - 0.04166666666666667 * eg_mat_fft(pp, qq + 1) + 0.02777777777777778 * eg_mat_fft(pp + 1, qq + 1) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 1) + 0.001736111111111111 * eg_mat_fft(pp - 2, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 2) + 0.01041666666666667 * eg_mat_fft(pp, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 2) + 0.001736111111111111 * eg_mat_fft(pp + 2, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq - 2) + 0.001736111111111111 * eg_mat_fft(pp + 2, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq - 1) + 0.02777777777777778 * eg_mat_fft(pp - 1, qq - 1) - 0.04166666666666667 * eg_mat_fft(pp, qq - 1) + 0.02777777777777778 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(5, 4) = 0.001736111111111111 * eg_mat_fft(pp - 1, qq - 2) - 0.0003472222222222222 * eg_mat_fft(pp - 2, qq - 2) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 1) - 0.001388888888888889 * eg_mat_fft(pp + 3, qq - 1) - 0.002083333333333333 * eg_mat_fft(pp - 2, qq) + 0.01041666666666667 * eg_mat_fft(pp - 1, qq) - 0.02083333333333333 * eg_mat_fft(pp, qq) + 0.02083333333333333 * eg_mat_fft(pp + 1, qq) - 0.01041666666666667 * eg_mat_fft(pp + 2, qq) + 0.002083333333333333 * eg_mat_fft(pp + 3, qq) + 0.001388888888888889 * eg_mat_fft(pp - 2, qq + 1) - 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 1) - 0.003472222222222222 * eg_mat_fft(pp, qq - 2) + 0.01388888888888889 * eg_mat_fft(pp, qq + 1) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 1) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 1) - 0.001388888888888889 * eg_mat_fft(pp + 3, qq + 1) - 0.0003472222222222222 * eg_mat_fft(pp - 2, qq + 2) + 0.001736111111111111 * eg_mat_fft(pp - 1, qq + 2) - 0.003472222222222222 * eg_mat_fft(pp, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 1, qq + 2) - 0.001736111111111111 * eg_mat_fft(pp + 2, qq + 2) + 0.0003472222222222222 * eg_mat_fft(pp + 3, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 1, qq - 2) - 0.001736111111111111 * eg_mat_fft(pp + 2, qq - 2) + 0.0003472222222222222 * eg_mat_fft(pp + 3, qq - 2) + 0.001388888888888889 * eg_mat_fft(pp - 2, qq - 1) - 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 1) + 0.01388888888888889 * eg_mat_fft(pp, qq - 1) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 5) = 0.0003472222222222222 * eg_mat_fft(pp + 2, qq - 1) - 0.001805555555555556 * eg_mat_fft(pp - 1, qq - 2) - 0.00006944444444444444 * eg_mat_fft(pp - 2, qq - 2) - 0.0006944444444444444 * eg_mat_fft(pp - 2, qq) - 0.01805555555555556 * eg_mat_fft(pp - 1, qq) - 0.04583333333333333 * eg_mat_fft(pp, qq) - 0.01805555555555556 * eg_mat_fft(pp + 1, qq) - 0.0006944444444444444 * eg_mat_fft(pp + 2, qq) + 0.0006944444444444444 * eg_mat_fft(pp - 2, qq + 1) + 0.01805555555555556 * eg_mat_fft(pp - 1, qq + 1) - 0.004583333333333333 * eg_mat_fft(pp, qq - 2) + 0.04583333333333333 * eg_mat_fft(pp, qq + 1) + 0.01805555555555556 * eg_mat_fft(pp + 1, qq + 1) + 0.0006944444444444444 * eg_mat_fft(pp + 2, qq + 1) - 0.0003472222222222222 * eg_mat_fft(pp - 2, qq + 2) - 0.009027777777777778 * eg_mat_fft(pp - 1, qq + 2) - 0.02291666666666667 * eg_mat_fft(pp, qq + 2) - 0.009027777777777778 * eg_mat_fft(pp + 1, qq + 2) - 0.0003472222222222222 * eg_mat_fft(pp + 2, qq + 2) - 0.001805555555555556 * eg_mat_fft(pp + 1, qq - 2) + 0.00006944444444444444 * eg_mat_fft(pp - 2, qq + 3) + 0.001805555555555556 * eg_mat_fft(pp - 1, qq + 3) + 0.004583333333333333 * eg_mat_fft(pp, qq + 3) + 0.001805555555555556 * eg_mat_fft(pp + 1, qq + 3) + 0.00006944444444444444 * eg_mat_fft(pp + 2, qq + 3) - 0.00006944444444444444 * eg_mat_fft(pp + 2, qq - 2) + 0.0003472222222222222 * eg_mat_fft(pp - 2, qq - 1) + 0.009027777777777778 * eg_mat_fft(pp - 1, qq - 1) + 0.02291666666666667 * eg_mat_fft(pp, qq - 1) + 0.009027777777777778 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 5) = 0.0003472222222222222 * eg_mat_fft(pp - 2, qq - 2) + 0.003472222222222222 * eg_mat_fft(pp - 1, qq - 2) + 0.001736111111111111 * eg_mat_fft(pp + 2, qq - 1) + 0.003472222222222222 * eg_mat_fft(pp - 2, qq) + 0.03472222222222222 * eg_mat_fft(pp - 1, qq) - 0.03472222222222222 * eg_mat_fft(pp + 1, qq) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 1) - 0.03472222222222222 * eg_mat_fft(pp - 1, qq + 1) + 0.03472222222222222 * eg_mat_fft(pp + 1, qq + 1) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 1) + 0.001736111111111111 * eg_mat_fft(pp - 2, qq + 2) + 0.01736111111111111 * eg_mat_fft(pp - 1, qq + 2) - 0.01736111111111111 * eg_mat_fft(pp + 1, qq + 2) - 0.001736111111111111 * eg_mat_fft(pp + 2, qq + 2) - 0.003472222222222222 * eg_mat_fft(pp + 1, qq - 2) - 0.0003472222222222222 * eg_mat_fft(pp - 2, qq + 3) - 0.003472222222222222 * eg_mat_fft(pp - 1, qq + 3) + 0.003472222222222222 * eg_mat_fft(pp + 1, qq + 3) + 0.0003472222222222222 * eg_mat_fft(pp + 2, qq + 3) - 0.0003472222222222222 * eg_mat_fft(pp + 2, qq - 2) - 0.001736111111111111 * eg_mat_fft(pp - 2, qq - 1) - 0.01736111111111111 * eg_mat_fft(pp - 1, qq - 1) + 0.01736111111111111 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(2, 5) = 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 1) - 0.001388888888888889 * eg_mat_fft(pp - 1, qq - 2) - 0.0006944444444444444 * eg_mat_fft(pp - 2, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq) - 0.01388888888888889 * eg_mat_fft(pp - 1, qq) + 0.04166666666666667 * eg_mat_fft(pp, qq) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq) + 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 1) + 0.01388888888888889 * eg_mat_fft(pp - 1, qq + 1) + 0.004166666666666667 * eg_mat_fft(pp, qq - 2) - 0.04166666666666667 * eg_mat_fft(pp, qq + 1) + 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 1) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 1) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 2) + 0.02083333333333333 * eg_mat_fft(pp, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 2) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) - 0.001388888888888889 * eg_mat_fft(pp + 1, qq - 2) + 0.0006944444444444444 * eg_mat_fft(pp - 2, qq + 3) + 0.001388888888888889 * eg_mat_fft(pp - 1, qq + 3) - 0.004166666666666667 * eg_mat_fft(pp, qq + 3) + 0.001388888888888889 * eg_mat_fft(pp + 1, qq + 3) + 0.0006944444444444444 * eg_mat_fft(pp + 2, qq + 3) - 0.0006944444444444444 * eg_mat_fft(pp + 2, qq - 2) + 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 1) + 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 1) - 0.02083333333333333 * eg_mat_fft(pp, qq - 1) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(3, 5) = 0.0006944444444444444 * eg_mat_fft(pp - 2, qq - 2) - 0.001388888888888889 * eg_mat_fft(pp - 1, qq - 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 1) + 0.006944444444444444 * eg_mat_fft(pp - 2, qq) - 0.01388888888888889 * eg_mat_fft(pp - 1, qq) + 0.01388888888888889 * eg_mat_fft(pp + 1, qq) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 1) + 0.01388888888888889 * eg_mat_fft(pp - 1, qq + 1) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 1) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 1) + 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 2) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) + 0.001388888888888889 * eg_mat_fft(pp + 1, qq - 2) - 0.0006944444444444444 * eg_mat_fft(pp - 2, qq + 3) + 0.001388888888888889 * eg_mat_fft(pp - 1, qq + 3) - 0.001388888888888889 * eg_mat_fft(pp + 1, qq + 3) + 0.0006944444444444444 * eg_mat_fft(pp + 2, qq + 3) - 0.0006944444444444444 * eg_mat_fft(pp + 2, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 1) + 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 1) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(4, 5) = 0.001388888888888889 * eg_mat_fft(pp - 1, qq - 2) - 0.0003472222222222222 * eg_mat_fft(pp - 2, qq - 2) + 0.001736111111111111 * eg_mat_fft(pp + 2, qq - 1) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq) + 0.01388888888888889 * eg_mat_fft(pp - 1, qq) - 0.02083333333333333 * eg_mat_fft(pp, qq) + 0.01388888888888889 * eg_mat_fft(pp + 1, qq) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq) + 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 1) - 0.01388888888888889 * eg_mat_fft(pp - 1, qq + 1) - 0.002083333333333333 * eg_mat_fft(pp, qq - 2) + 0.02083333333333333 * eg_mat_fft(pp, qq + 1) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 1) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 1) - 0.001736111111111111 * eg_mat_fft(pp - 2, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 2) - 0.01041666666666667 * eg_mat_fft(pp, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 2) - 0.001736111111111111 * eg_mat_fft(pp + 2, qq + 2) + 0.001388888888888889 * eg_mat_fft(pp + 1, qq - 2) + 0.0003472222222222222 * eg_mat_fft(pp - 2, qq + 3) - 0.001388888888888889 * eg_mat_fft(pp - 1, qq + 3) + 0.002083333333333333 * eg_mat_fft(pp, qq + 3) - 0.001388888888888889 * eg_mat_fft(pp + 1, qq + 3) + 0.0003472222222222222 * eg_mat_fft(pp + 2, qq + 3) - 0.0003472222222222222 * eg_mat_fft(pp + 2, qq - 2) + 0.001736111111111111 * eg_mat_fft(pp - 2, qq - 1) - 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 1) + 0.01041666666666667 * eg_mat_fft(pp, qq - 1) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(5, 5) = 0.00006944444444444444 * eg_mat_fft(pp - 2, qq - 2) - 0.0003472222222222222 * eg_mat_fft(pp - 1, qq - 2) - 0.001736111111111111 * eg_mat_fft(pp + 2, qq - 1) + 0.0003472222222222222 * eg_mat_fft(pp + 3, qq - 1) + 0.0006944444444444444 * eg_mat_fft(pp - 2, qq) - 0.003472222222222222 * eg_mat_fft(pp - 1, qq) + 0.006944444444444444 * eg_mat_fft(pp, qq) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq) - 0.0006944444444444444 * eg_mat_fft(pp + 3, qq) - 0.0006944444444444444 * eg_mat_fft(pp - 2, qq + 1) + 0.003472222222222222 * eg_mat_fft(pp - 1, qq + 1) + 0.0006944444444444444 * eg_mat_fft(pp, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp, qq + 1) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 1) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 1) + 0.0006944444444444444 * eg_mat_fft(pp + 3, qq + 1) + 0.0003472222222222222 * eg_mat_fft(pp - 2, qq + 2) - 0.001736111111111111 * eg_mat_fft(pp - 1, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp, qq + 2) - 0.003472222222222222 * eg_mat_fft(pp + 1, qq + 2) + 0.001736111111111111 * eg_mat_fft(pp + 2, qq + 2) - 0.0003472222222222222 * eg_mat_fft(pp + 3, qq + 2) - 0.0006944444444444444 * eg_mat_fft(pp + 1, qq - 2) - 0.00006944444444444444 * eg_mat_fft(pp - 2, qq + 3) + 0.0003472222222222222 * eg_mat_fft(pp - 1, qq + 3) - 0.0006944444444444444 * eg_mat_fft(pp, qq + 3) + 0.0006944444444444444 * eg_mat_fft(pp + 1, qq + 3) - 0.0003472222222222222 * eg_mat_fft(pp + 2, qq + 3) + 0.00006944444444444444 * eg_mat_fft(pp + 3, qq + 3) + 0.0003472222222222222 * eg_mat_fft(pp + 2, qq - 2) - 0.00006944444444444444 * eg_mat_fft(pp + 3, qq - 2) - 0.0003472222222222222 * eg_mat_fft(pp - 2, qq - 1) + 0.001736111111111111 * eg_mat_fft(pp - 1, qq - 1) - 0.003472222222222222 * eg_mat_fft(pp, qq - 1) + 0.003472222222222222 * eg_mat_fft(pp + 1, qq - 1);

					interpcoef_mat.eg_mat[pp][qq].valid = true;
					interpcoef_mat.valid_mat[pp][qq] = true;
				}
				});
		}
		else
		{

			int data_size_rows = eg_mat.rows();
			int data_size_cols = eg_mat.cols();
			Get_Bicvar_gpu_float(eg_mat.data(), interpcoef_mat.eg_mat[0], eg_mat.cols(), eg_mat.rows(), Interpolation_method::Quintic_Interpolation);
			for (int ii = 0; ii < data_size_rows * data_size_cols; ii++)
			{
				interpcoef_mat.valid_mat[0][ii] = interpcoef_mat.eg_mat[0][ii].valid;
			}
		}
		if (!need_stop)
		{
			finished_inter = true;
		}
		return true;
	}
	bool Image2D::perform_interpcoef(bool cal_now)
	{
		finished_inter = false;
		if (!load_valid_image)
		{
			return false;
		}
		if (interpcoef_mat.eg_mat != nullptr)
		{
			interpcoef_mat.Reset_InterpCoef(width, height);
		}
		else
		{
			interpcoef_mat.Set(width, height);
		}

		if (!cal_now)
		{
			if (DIC_P.interpolation_base == Interpolation_method::Quintic_Interpolation)
			{
				get_fft_ipp(&eg_mat, &eg_mat_fft);
			}
			return true;
		}

		if (!DIC_P.used_gpu)
		{
			get_bicvar();
		}
		else
		{
			get_bicvar_gpu();
		}
		if (!need_stop)
		{
			finished_inter = true;
		}
		return true;
	}

	bool Image2D::perform_hess()
	{
		finished_hess = false;
		if (!load_valid_image)
		{
			return false;
		}
		if (hess_mat.hess_valid() || hess_mat.hess2_valid())
		{
			hess_mat.Delete2D_Hess();
		}
		if (interpcoef_mat.eg_mat == nullptr)
		{
			if (!perform_interpcoef())
			{
				return false;
			}
			if (!DIC_P.used_gpu)
			{
				hess_mat.Set(width, height, DIC_P.order);
				switch (DIC_P.order)
				{
				case First_order:
					get_hess();
					break;
				case Second_order:
					get_hess2();
					break;
				case D32_mixed:
					get_hess();
					get_hess2();
					break;
				default:
					get_hess();
					break;
				}
			}
			else
			{
				hess_mat.Set(width, height, DIC_P.order);
				switch (DIC_P.order)
				{
				case First_order:
					get_hess_gpu();
					break;
				case Second_order:
					get_hess2_gpu();
					break;
				case D32_mixed:
					get_hess_gpu();
					get_hess2_gpu();
					break;
				default:
					get_hess_gpu();
					break;
				}
			}
		}
		else
		{
			hess_mat.Set(width, height, DIC_P.order);
			if (!DIC_P.used_gpu)
			{
				switch (DIC_P.order)
				{
				case First_order:
					get_hess();
					break;
				case Second_order:
					get_hess2();
					break;
				case D32_mixed:
					get_hess();
					get_hess2();
					break;
				default:
					get_hess();
					break;
				}

				if (need_stop)
				{
					if (hess_mat.hess_valid() || hess_mat.hess2_valid())
					{
						hess_mat.Delete2D_Hess();
					}
				}
			}
			else
			{
				switch (DIC_P.order)
				{
				case First_order:
					get_hess_gpu();
					break;
				case Second_order:
					get_hess2_gpu();
					break;
				case D32_mixed:
					get_hess_gpu();
					get_hess2_gpu();
					break;
				default:
					get_hess_gpu();
					break;
				}
			}
		}
		if (!need_stop)
		{
			finished_hess = true;
		}
		return true;
	}


	void Image2D::get_statistic(Eigen::MatrixXf* value_mat, int window_R, Image2D_Mean* sta_mat, Window_Cross_type cross)
	{
		for (int ii = 0; ii < eg_mat.rows(); ++ii)
		{
			for (int jj = 0; jj < eg_mat.cols(); ++jj)
			{
				sta_mat->eg_mat[ii][jj].valid = false;
			}
		}
		switch (cross)
		{
		case Circle_type:
		{

			float Num_weight = 0;
			int duak_R = window_R * window_R;
			Eigen::MatrixXf Cross_matrix = Eigen::MatrixXf::Zero(window_R * 2 + 1, window_R * 2 + 1);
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

			int rows = eg_mat.rows();
			int cols = eg_mat.cols();

			tbb::parallel_for(
				tbb::blocked_range2d<int>(window_R, eg_mat.rows() - window_R - 1, window_R, eg_mat.cols() - window_R - 1),
				[&](const tbb::blocked_range2d<int>& r) {
					for (int ii = r.rows().begin(); ii != r.rows().end(); ++ii) {
						for (int jj = r.cols().begin(); jj != r.cols().end(); ++jj) {
							float mean_value = 0;
							for (int pp = ii - window_R; pp <= ii + window_R; ++pp) {
								for (int qq = jj - window_R; qq <= jj + window_R; ++qq) {
									if (Cross_matrix(pp + window_R - ii, qq + window_R - jj)) {
										mean_value += eg_mat(pp, qq);
									}
								}
							}
							sta_mat->eg_mat[ii][jj].mean_val = mean_value / Num_weight;
						}
					}
				});
		}
			break;
		default:
		{

			float Num_weight = 0;
			int duak_R = window_R * window_R;
			float delta_x = 0, delta_y = 0;

			int rows = eg_mat.rows();
			int cols = eg_mat.cols();

			// 计算积分图
			Eigen::MatrixXf integral_image(rows + 1, cols + 1);
			integral_image.setZero();

			for (int i = 1; i <= rows; ++i)
			{
				for (int j = 1; j <= cols; ++j)
				{
					integral_image(i, j) = eg_mat(i - 1, j - 1) + integral_image(i - 1, j) + integral_image(i, j - 1) - integral_image(i - 1, j - 1);
				}
			}

			int window_size = 2 * window_R + 1;
			int window_area = window_size * window_size;

			// 使用积分图计算均值
			for (int ii = window_R; ii < (eg_mat.rows() - window_R - 1); ++ii)
			{
				for (int jj = window_R; jj < (eg_mat.cols() - window_R - 1); ++jj)
				{
					int x1 = ii - window_R;
					int x2 = ii + window_R;
					int y1 = jj - window_R;
					int y2 = jj + window_R;

					float sum = integral_image(x2 + 1, y2 + 1) - integral_image(x1, y2 + 1) - integral_image(x2 + 1, y1) + integral_image(x1, y1);

					sta_mat->eg_mat[ii][jj].mean_val = sum / window_area;
				}
			}
		}
			break;
		}
	}
	float Image2D::get_mean_pixel(int pp, int qq)
	{
		auto window = eg_mat.block(pp - DIC_P.radius, qq - DIC_P.radius, 2 * DIC_P.radius + 1, 2 * DIC_P.radius + 1);
		return window.mean();
	}
	const float BC_MATRIX[4][4] =
	{
		{ -144.0f / 336.0f, 384.0f / 336.0f, -384.0f / 336.0f, 144.0f / 336.0f },
		{ 342.0f / 336.0f, -702.0f / 336.0f, 450.0f / 336.0f, -90.0f / 336.0f },
		{ -198.0f / 336.0f, -18.0f / 336.0f, 270.0f / 336.0f, -54.0f / 336.0f },
		{ 0.0f, 1.0f, 0.0f, 0.0f}
	};
	void Image2D::get_bicvar_pixel(int pp, int qq, Interpolation_method interp)
	{
		//sbsbsb
		switch (interp)
		{
		case Neareast_Interpolation:
		{
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 0) = 1.0 * eg_mat(pp + 1, qq) - 1.0 * eg_mat(pp, qq);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 1) = 1.0 * eg_mat(pp, qq + 1) - 1.0 * eg_mat(pp, qq);
			interpcoef_mat.eg_mat[pp][qq].valid = true;
			interpcoef_mat.valid_mat[pp][qq] = true;
		}
		break;
		case Liner_Interpolation:
		{
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 0) = 1.0 * eg_mat(pp, qq);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 0) = 1.0 * eg_mat(pp + 1, qq) - 1.0 * eg_mat(pp, qq);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 1) = 1.0 * eg_mat(pp, qq + 1) - 1.0 * eg_mat(pp, qq);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 1) = 1.0 * eg_mat(pp, qq) + 1.0 * eg_mat(pp + 1, qq + 1)
				- 1.0 * eg_mat(pp + 1, qq) - 1.0 * eg_mat(pp, qq + 1);
			interpcoef_mat.eg_mat[pp][qq].valid = true;
			interpcoef_mat.valid_mat[pp][qq] = true;
		}
		break;
		case Cubic_Interpolation:
		{
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 0) = eg_mat(pp, qq);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 0) = (45 * eg_mat(pp + 1, qq)) / 56 - (3 * eg_mat(pp, qq)) / 56 - (33 * eg_mat(pp - 1, qq)) / 56 - (9 * eg_mat(pp + 2, qq)) / 56;
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(2, 0) = (57 * eg_mat(pp - 1, qq)) / 56 - (117 * eg_mat(pp, qq)) / 56 + (75 * eg_mat(pp + 1, qq)) / 56 - (15 * eg_mat(pp + 2, qq)) / 56;
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(3, 0) = (8 * eg_mat(pp, qq)) / 7 - (3 * eg_mat(pp - 1, qq)) / 7 - (8 * eg_mat(pp + 1, qq)) / 7 + (3 * eg_mat(pp + 2, qq)) / 7;
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 1) = (45 * eg_mat(pp, qq + 1)) / 56 - (3 * eg_mat(pp, qq)) / 56 - (33 * eg_mat(pp, qq - 1)) / 56 - (9 * eg_mat(pp, qq + 2)) / 56;
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 1) = (1089 * eg_mat(pp - 1, qq - 1)) / 3136 + (99 * eg_mat(pp - 1, qq)) / 3136 - (1485 * eg_mat(pp - 1, qq + 1)) / 3136 + (297 * eg_mat(pp - 1, qq + 2)) / 3136 + (99 * eg_mat(pp, qq - 1)) / 3136 + (9 * eg_mat(pp, qq)) / 3136 - (135 * eg_mat(pp, qq + 1)) / 3136 + (27 * eg_mat(pp, qq + 2)) / 3136 - (1485 * eg_mat(pp + 1, qq - 1)) / 3136 - (135 * eg_mat(pp + 1, qq)) / 3136 + (2025 * eg_mat(pp + 1, qq + 1)) / 3136 - (405 * eg_mat(pp + 1, qq + 2)) / 3136 + (297 * eg_mat(pp + 2, qq - 1)) / 3136 + (27 * eg_mat(pp + 2, qq)) / 3136 - (405 * eg_mat(pp + 2, qq + 1)) / 3136 + (81 * eg_mat(pp + 2, qq + 2)) / 3136;
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(2, 1) = (2565 * eg_mat(pp - 1, qq + 1)) / 3136 - (171 * eg_mat(pp - 1, qq)) / 3136 - (1881 * eg_mat(pp - 1, qq - 1)) / 3136 - (513 * eg_mat(pp - 1, qq + 2)) / 3136 + (3861 * eg_mat(pp, qq - 1)) / 3136 + (351 * eg_mat(pp, qq)) / 3136 - (5265 * eg_mat(pp, qq + 1)) / 3136 + (1053 * eg_mat(pp, qq + 2)) / 3136 - (2475 * eg_mat(pp + 1, qq - 1)) / 3136 - (225 * eg_mat(pp + 1, qq)) / 3136 + (3375 * eg_mat(pp + 1, qq + 1)) / 3136 - (675 * eg_mat(pp + 1, qq + 2)) / 3136 + (495 * eg_mat(pp + 2, qq - 1)) / 3136 + (45 * eg_mat(pp + 2, qq)) / 3136 - (675 * eg_mat(pp + 2, qq + 1)) / 3136 + (135 * eg_mat(pp + 2, qq + 2)) / 3136;
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(3, 1) = (99 * eg_mat(pp - 1, qq - 1)) / 392 + (9 * eg_mat(pp - 1, qq)) / 392 - (135 * eg_mat(pp - 1, qq + 1)) / 392 + (27 * eg_mat(pp - 1, qq + 2)) / 392 - (33 * eg_mat(pp, qq - 1)) / 49 - (3 * eg_mat(pp, qq)) / 49 + (45 * eg_mat(pp, qq + 1)) / 49 - (9 * eg_mat(pp, qq + 2)) / 49 + (33 * eg_mat(pp + 1, qq - 1)) / 49 + (3 * eg_mat(pp + 1, qq)) / 49 - (45 * eg_mat(pp + 1, qq + 1)) / 49 + (9 * eg_mat(pp + 1, qq + 2)) / 49 - (99 * eg_mat(pp + 2, qq - 1)) / 392 - (9 * eg_mat(pp + 2, qq)) / 392 + (135 * eg_mat(pp + 2, qq + 1)) / 392 - (27 * eg_mat(pp + 2, qq + 2)) / 392;
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 2) = (57 * eg_mat(pp, qq - 1)) / 56 - (117 * eg_mat(pp, qq)) / 56 + (75 * eg_mat(pp, qq + 1)) / 56 - (15 * eg_mat(pp, qq + 2)) / 56;
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 2) = (3861 * eg_mat(pp - 1, qq)) / 3136 - (1881 * eg_mat(pp - 1, qq - 1)) / 3136 - (2475 * eg_mat(pp - 1, qq + 1)) / 3136 + (495 * eg_mat(pp - 1, qq + 2)) / 3136 - (171 * eg_mat(pp, qq - 1)) / 3136 + (351 * eg_mat(pp, qq)) / 3136 - (225 * eg_mat(pp, qq + 1)) / 3136 + (45 * eg_mat(pp, qq + 2)) / 3136 + (2565 * eg_mat(pp + 1, qq - 1)) / 3136 - (5265 * eg_mat(pp + 1, qq)) / 3136 + (3375 * eg_mat(pp + 1, qq + 1)) / 3136 - (675 * eg_mat(pp + 1, qq + 2)) / 3136 - (513 * eg_mat(pp + 2, qq - 1)) / 3136 + (1053 * eg_mat(pp + 2, qq)) / 3136 - (675 * eg_mat(pp + 2, qq + 1)) / 3136 + (135 * eg_mat(pp + 2, qq + 2)) / 3136;
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(2, 2) = (3249 * eg_mat(pp - 1, qq - 1)) / 3136 - (6669 * eg_mat(pp - 1, qq)) / 3136 + (4275 * eg_mat(pp - 1, qq + 1)) / 3136 - (855 * eg_mat(pp - 1, qq + 2)) / 3136 - (6669 * eg_mat(pp, qq - 1)) / 3136 + (13689 * eg_mat(pp, qq)) / 3136 - (8775 * eg_mat(pp, qq + 1)) / 3136 + (1755 * eg_mat(pp, qq + 2)) / 3136 + (4275 * eg_mat(pp + 1, qq - 1)) / 3136 - (8775 * eg_mat(pp + 1, qq)) / 3136 + (5625 * eg_mat(pp + 1, qq + 1)) / 3136 - (1125 * eg_mat(pp + 1, qq + 2)) / 3136 - (855 * eg_mat(pp + 2, qq - 1)) / 3136 + (1755 * eg_mat(pp + 2, qq)) / 3136 - (1125 * eg_mat(pp + 2, qq + 1)) / 3136 + (225 * eg_mat(pp + 2, qq + 2)) / 3136;
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(3, 2) = (351 * eg_mat(pp - 1, qq)) / 392 - (171 * eg_mat(pp - 1, qq - 1)) / 392 - (225 * eg_mat(pp - 1, qq + 1)) / 392 + (45 * eg_mat(pp - 1, qq + 2)) / 392 + (57 * eg_mat(pp, qq - 1)) / 49 - (117 * eg_mat(pp, qq)) / 49 + (75 * eg_mat(pp, qq + 1)) / 49 - (15 * eg_mat(pp, qq + 2)) / 49 - (57 * eg_mat(pp + 1, qq - 1)) / 49 + (117 * eg_mat(pp + 1, qq)) / 49 - (75 * eg_mat(pp + 1, qq + 1)) / 49 + (15 * eg_mat(pp + 1, qq + 2)) / 49 + (171 * eg_mat(pp + 2, qq - 1)) / 392 - (351 * eg_mat(pp + 2, qq)) / 392 + (225 * eg_mat(pp + 2, qq + 1)) / 392 - (45 * eg_mat(pp + 2, qq + 2)) / 392;
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 3) = (8 * eg_mat(pp, qq)) / 7 - (3 * eg_mat(pp, qq - 1)) / 7 - (8 * eg_mat(pp, qq + 1)) / 7 + (3 * eg_mat(pp, qq + 2)) / 7;
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 3) = (99 * eg_mat(pp - 1, qq - 1)) / 392 - (33 * eg_mat(pp - 1, qq)) / 49 + (33 * eg_mat(pp - 1, qq + 1)) / 49 - (99 * eg_mat(pp - 1, qq + 2)) / 392 + (9 * eg_mat(pp, qq - 1)) / 392 - (3 * eg_mat(pp, qq)) / 49 + (3 * eg_mat(pp, qq + 1)) / 49 - (9 * eg_mat(pp, qq + 2)) / 392 - (135 * eg_mat(pp + 1, qq - 1)) / 392 + (45 * eg_mat(pp + 1, qq)) / 49 - (45 * eg_mat(pp + 1, qq + 1)) / 49 + (135 * eg_mat(pp + 1, qq + 2)) / 392 + (27 * eg_mat(pp + 2, qq - 1)) / 392 - (9 * eg_mat(pp + 2, qq)) / 49 + (9 * eg_mat(pp + 2, qq + 1)) / 49 - (27 * eg_mat(pp + 2, qq + 2)) / 392;
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(2, 3) = (57 * eg_mat(pp - 1, qq)) / 49 - (171 * eg_mat(pp - 1, qq - 1)) / 392 - (57 * eg_mat(pp - 1, qq + 1)) / 49 + (171 * eg_mat(pp - 1, qq + 2)) / 392 + (351 * eg_mat(pp, qq - 1)) / 392 - (117 * eg_mat(pp, qq)) / 49 + (117 * eg_mat(pp, qq + 1)) / 49 - (351 * eg_mat(pp, qq + 2)) / 392 - (225 * eg_mat(pp + 1, qq - 1)) / 392 + (75 * eg_mat(pp + 1, qq)) / 49 - (75 * eg_mat(pp + 1, qq + 1)) / 49 + (225 * eg_mat(pp + 1, qq + 2)) / 392 + (45 * eg_mat(pp + 2, qq - 1)) / 392 - (15 * eg_mat(pp + 2, qq)) / 49 + (15 * eg_mat(pp + 2, qq + 1)) / 49 - (45 * eg_mat(pp + 2, qq + 2)) / 392;
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(3, 3) = (9 * eg_mat(pp - 1, qq - 1)) / 49 - (24 * eg_mat(pp - 1, qq)) / 49 + (24 * eg_mat(pp - 1, qq + 1)) / 49 - (9 * eg_mat(pp - 1, qq + 2)) / 49 - (24 * eg_mat(pp, qq - 1)) / 49 + (64 * eg_mat(pp, qq)) / 49 - (64 * eg_mat(pp, qq + 1)) / 49 + (24 * eg_mat(pp, qq + 2)) / 49 + (24 * eg_mat(pp + 1, qq - 1)) / 49 - (64 * eg_mat(pp + 1, qq)) / 49 + (64 * eg_mat(pp + 1, qq + 1)) / 49 - (24 * eg_mat(pp + 1, qq + 2)) / 49 - (9 * eg_mat(pp + 2, qq - 1)) / 49 + (24 * eg_mat(pp + 2, qq)) / 49 - (24 * eg_mat(pp + 2, qq + 1)) / 49 + (9 * eg_mat(pp + 2, qq + 2)) / 49;
			interpcoef_mat.eg_mat[pp][qq].valid = true;
			interpcoef_mat.valid_mat[pp][qq] = true;
		}
		break;
		default:
		{
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 0) = 0.00006944444444444444 * eg_mat_fft(pp - 2, qq - 2) + 0.001805555555555556 * eg_mat_fft(pp - 1, qq - 2) + 0.001805555555555556 * eg_mat_fft(pp + 2, qq - 1) + 0.004583333333333333 * eg_mat_fft(pp - 2, qq) + 0.1191666666666667 * eg_mat_fft(pp - 1, qq) + 0.3025 * eg_mat_fft(pp, qq) + 0.1191666666666667 * eg_mat_fft(pp + 1, qq) + 0.004583333333333333 * eg_mat_fft(pp + 2, qq) + 0.001805555555555556 * eg_mat_fft(pp - 2, qq + 1) + 0.04694444444444444 * eg_mat_fft(pp - 1, qq + 1) + 0.004583333333333333 * eg_mat_fft(pp, qq - 2) + 0.1191666666666667 * eg_mat_fft(pp, qq + 1) + 0.04694444444444444 * eg_mat_fft(pp + 1, qq + 1) + 0.001805555555555556 * eg_mat_fft(pp + 2, qq + 1) + 0.00006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.001805555555555556 * eg_mat_fft(pp - 1, qq + 2) + 0.004583333333333333 * eg_mat_fft(pp, qq + 2) + 0.001805555555555556 * eg_mat_fft(pp + 1, qq + 2) + 0.00006944444444444444 * eg_mat_fft(pp + 2, qq + 2) + 0.001805555555555556 * eg_mat_fft(pp + 1, qq - 2) + 0.00006944444444444444 * eg_mat_fft(pp + 2, qq - 2) + 0.001805555555555556 * eg_mat_fft(pp - 2, qq - 1) + 0.04694444444444444 * eg_mat_fft(pp - 1, qq - 1) + 0.1191666666666667 * eg_mat_fft(pp, qq - 1) + 0.04694444444444444 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 0) = 0.009027777777777778 * eg_mat_fft(pp + 2, qq - 1) - 0.003472222222222222 * eg_mat_fft(pp - 1, qq - 2) - 0.0003472222222222222 * eg_mat_fft(pp - 2, qq - 2) - 0.02291666666666667 * eg_mat_fft(pp - 2, qq) - 0.2291666666666667 * eg_mat_fft(pp - 1, qq) + 0.2291666666666667 * eg_mat_fft(pp + 1, qq) + 0.02291666666666667 * eg_mat_fft(pp + 2, qq) - 0.009027777777777778 * eg_mat_fft(pp - 2, qq + 1) - 0.09027777777777778 * eg_mat_fft(pp - 1, qq + 1) + 0.09027777777777778 * eg_mat_fft(pp + 1, qq + 1) + 0.009027777777777778 * eg_mat_fft(pp + 2, qq + 1) - 0.0003472222222222222 * eg_mat_fft(pp - 2, qq + 2) - 0.003472222222222222 * eg_mat_fft(pp - 1, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 1, qq + 2) + 0.0003472222222222222 * eg_mat_fft(pp + 2, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 1, qq - 2) + 0.0003472222222222222 * eg_mat_fft(pp + 2, qq - 2) - 0.009027777777777778 * eg_mat_fft(pp - 2, qq - 1) - 0.09027777777777778 * eg_mat_fft(pp - 1, qq - 1) + 0.09027777777777778 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(2, 0) = 0.0006944444444444444 * eg_mat_fft(pp - 2, qq - 2) + 0.001388888888888889 * eg_mat_fft(pp - 1, qq - 2) + 0.01805555555555556 * eg_mat_fft(pp + 2, qq - 1) + 0.04583333333333333 * eg_mat_fft(pp - 2, qq) + 0.09166666666666667 * eg_mat_fft(pp - 1, qq) - 0.275 * eg_mat_fft(pp, qq) + 0.09166666666666667 * eg_mat_fft(pp + 1, qq) + 0.04583333333333333 * eg_mat_fft(pp + 2, qq) + 0.01805555555555556 * eg_mat_fft(pp - 2, qq + 1) + 0.03611111111111111 * eg_mat_fft(pp - 1, qq + 1) - 0.004166666666666667 * eg_mat_fft(pp, qq - 2) - 0.1083333333333333 * eg_mat_fft(pp, qq + 1) + 0.03611111111111111 * eg_mat_fft(pp + 1, qq + 1) + 0.01805555555555556 * eg_mat_fft(pp + 2, qq + 1) + 0.0006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.001388888888888889 * eg_mat_fft(pp - 1, qq + 2) - 0.004166666666666667 * eg_mat_fft(pp, qq + 2) + 0.001388888888888889 * eg_mat_fft(pp + 1, qq + 2) + 0.0006944444444444444 * eg_mat_fft(pp + 2, qq + 2) + 0.001388888888888889 * eg_mat_fft(pp + 1, qq - 2) + 0.0006944444444444444 * eg_mat_fft(pp + 2, qq - 2) + 0.01805555555555556 * eg_mat_fft(pp - 2, qq - 1) + 0.03611111111111111 * eg_mat_fft(pp - 1, qq - 1) - 0.1083333333333333 * eg_mat_fft(pp, qq - 1) + 0.03611111111111111 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(3, 0) = 0.001388888888888889 * eg_mat_fft(pp - 1, qq - 2) - 0.0006944444444444444 * eg_mat_fft(pp - 2, qq - 2) + 0.01805555555555556 * eg_mat_fft(pp + 2, qq - 1) - 0.04583333333333333 * eg_mat_fft(pp - 2, qq) + 0.09166666666666667 * eg_mat_fft(pp - 1, qq) - 0.09166666666666667 * eg_mat_fft(pp + 1, qq) + 0.04583333333333333 * eg_mat_fft(pp + 2, qq) - 0.01805555555555556 * eg_mat_fft(pp - 2, qq + 1) + 0.03611111111111111 * eg_mat_fft(pp - 1, qq + 1) - 0.03611111111111111 * eg_mat_fft(pp + 1, qq + 1) + 0.01805555555555556 * eg_mat_fft(pp + 2, qq + 1) - 0.0006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.001388888888888889 * eg_mat_fft(pp - 1, qq + 2) - 0.001388888888888889 * eg_mat_fft(pp + 1, qq + 2) + 0.0006944444444444444 * eg_mat_fft(pp + 2, qq + 2) - 0.001388888888888889 * eg_mat_fft(pp + 1, qq - 2) + 0.0006944444444444444 * eg_mat_fft(pp + 2, qq - 2) - 0.01805555555555556 * eg_mat_fft(pp - 2, qq - 1) + 0.03611111111111111 * eg_mat_fft(pp - 1, qq - 1) - 0.03611111111111111 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(4, 0) = 0.0003472222222222222 * eg_mat_fft(pp - 2, qq - 2) - 0.001388888888888889 * eg_mat_fft(pp - 1, qq - 2) + 0.009027777777777778 * eg_mat_fft(pp + 2, qq - 1) + 0.02291666666666667 * eg_mat_fft(pp - 2, qq) - 0.09166666666666667 * eg_mat_fft(pp - 1, qq) + 0.1375 * eg_mat_fft(pp, qq) - 0.09166666666666667 * eg_mat_fft(pp + 1, qq) + 0.02291666666666667 * eg_mat_fft(pp + 2, qq) + 0.009027777777777778 * eg_mat_fft(pp - 2, qq + 1) - 0.03611111111111111 * eg_mat_fft(pp - 1, qq + 1) + 0.002083333333333333 * eg_mat_fft(pp, qq - 2) + 0.05416666666666667 * eg_mat_fft(pp, qq + 1) - 0.03611111111111111 * eg_mat_fft(pp + 1, qq + 1) + 0.009027777777777778 * eg_mat_fft(pp + 2, qq + 1) + 0.0003472222222222222 * eg_mat_fft(pp - 2, qq + 2) - 0.001388888888888889 * eg_mat_fft(pp - 1, qq + 2) + 0.002083333333333333 * eg_mat_fft(pp, qq + 2) - 0.001388888888888889 * eg_mat_fft(pp + 1, qq + 2) + 0.0003472222222222222 * eg_mat_fft(pp + 2, qq + 2) - 0.001388888888888889 * eg_mat_fft(pp + 1, qq - 2) + 0.0003472222222222222 * eg_mat_fft(pp + 2, qq - 2) + 0.009027777777777778 * eg_mat_fft(pp - 2, qq - 1) - 0.03611111111111111 * eg_mat_fft(pp - 1, qq - 1) + 0.05416666666666667 * eg_mat_fft(pp, qq - 1) - 0.03611111111111111 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(5, 0) = 0.0003472222222222222 * eg_mat_fft(pp - 1, qq - 2) - 0.00006944444444444444 * eg_mat_fft(pp - 2, qq - 2) - 0.009027777777777778 * eg_mat_fft(pp + 2, qq - 1) + 0.001805555555555556 * eg_mat_fft(pp + 3, qq - 1) - 0.004583333333333333 * eg_mat_fft(pp - 2, qq) + 0.02291666666666667 * eg_mat_fft(pp - 1, qq) - 0.04583333333333333 * eg_mat_fft(pp, qq) + 0.04583333333333333 * eg_mat_fft(pp + 1, qq) - 0.02291666666666667 * eg_mat_fft(pp + 2, qq) + 0.004583333333333333 * eg_mat_fft(pp + 3, qq) - 0.001805555555555556 * eg_mat_fft(pp - 2, qq + 1) + 0.009027777777777778 * eg_mat_fft(pp - 1, qq + 1) - 0.0006944444444444444 * eg_mat_fft(pp, qq - 2) - 0.01805555555555556 * eg_mat_fft(pp, qq + 1) + 0.01805555555555556 * eg_mat_fft(pp + 1, qq + 1) - 0.009027777777777778 * eg_mat_fft(pp + 2, qq + 1) + 0.001805555555555556 * eg_mat_fft(pp + 3, qq + 1) - 0.00006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.0003472222222222222 * eg_mat_fft(pp - 1, qq + 2) - 0.0006944444444444444 * eg_mat_fft(pp, qq + 2) + 0.0006944444444444444 * eg_mat_fft(pp + 1, qq + 2) - 0.0003472222222222222 * eg_mat_fft(pp + 2, qq + 2) + 0.00006944444444444444 * eg_mat_fft(pp + 3, qq + 2) + 0.0006944444444444444 * eg_mat_fft(pp + 1, qq - 2) - 0.0003472222222222222 * eg_mat_fft(pp + 2, qq - 2) + 0.00006944444444444444 * eg_mat_fft(pp + 3, qq - 2) - 0.001805555555555556 * eg_mat_fft(pp - 2, qq - 1) + 0.009027777777777778 * eg_mat_fft(pp - 1, qq - 1) - 0.01805555555555556 * eg_mat_fft(pp, qq - 1) + 0.01805555555555556 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 1) = 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 1) - 0.009027777777777778 * eg_mat_fft(pp - 1, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 1) - 0.0003472222222222222 * eg_mat_fft(pp - 2, qq - 2) + 0.09027777777777778 * eg_mat_fft(pp - 1, qq + 1) - 0.02291666666666667 * eg_mat_fft(pp, qq - 2) + 0.2291666666666667 * eg_mat_fft(pp, qq + 1) + 0.09027777777777778 * eg_mat_fft(pp + 1, qq + 1) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 1) + 0.0003472222222222222 * eg_mat_fft(pp - 2, qq + 2) + 0.009027777777777778 * eg_mat_fft(pp - 1, qq + 2) + 0.02291666666666667 * eg_mat_fft(pp, qq + 2) + 0.009027777777777778 * eg_mat_fft(pp + 1, qq + 2) + 0.0003472222222222222 * eg_mat_fft(pp + 2, qq + 2) - 0.009027777777777778 * eg_mat_fft(pp + 1, qq - 2) - 0.0003472222222222222 * eg_mat_fft(pp + 2, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 1) - 0.09027777777777778 * eg_mat_fft(pp - 1, qq - 1) - 0.2291666666666667 * eg_mat_fft(pp, qq - 1) - 0.09027777777777778 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 1) = 0.001736111111111111 * eg_mat_fft(pp - 2, qq - 2) + 0.01736111111111111 * eg_mat_fft(pp - 1, qq - 2) - 0.01736111111111111 * eg_mat_fft(pp + 2, qq - 1) - 0.01736111111111111 * eg_mat_fft(pp - 2, qq + 1) - 0.1736111111111111 * eg_mat_fft(pp - 1, qq + 1) + 0.1736111111111111 * eg_mat_fft(pp + 1, qq + 1) + 0.01736111111111111 * eg_mat_fft(pp + 2, qq + 1) - 0.001736111111111111 * eg_mat_fft(pp - 2, qq + 2) - 0.01736111111111111 * eg_mat_fft(pp - 1, qq + 2) + 0.01736111111111111 * eg_mat_fft(pp + 1, qq + 2) + 0.001736111111111111 * eg_mat_fft(pp + 2, qq + 2) - 0.01736111111111111 * eg_mat_fft(pp + 1, qq - 2) - 0.001736111111111111 * eg_mat_fft(pp + 2, qq - 2) + 0.01736111111111111 * eg_mat_fft(pp - 2, qq - 1) + 0.1736111111111111 * eg_mat_fft(pp - 1, qq - 1) - 0.1736111111111111 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(2, 1) = 0.03472222222222222 * eg_mat_fft(pp - 2, qq + 1) - 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 2) - 0.03472222222222222 * eg_mat_fft(pp + 2, qq - 1) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 2) + 0.06944444444444444 * eg_mat_fft(pp - 1, qq + 1) + 0.02083333333333333 * eg_mat_fft(pp, qq - 2) - 0.2083333333333333 * eg_mat_fft(pp, qq + 1) + 0.06944444444444444 * eg_mat_fft(pp + 1, qq + 1) + 0.03472222222222222 * eg_mat_fft(pp + 2, qq + 1) + 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 2) - 0.02083333333333333 * eg_mat_fft(pp, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 2) - 0.03472222222222222 * eg_mat_fft(pp - 2, qq - 1) - 0.06944444444444444 * eg_mat_fft(pp - 1, qq - 1) + 0.2083333333333333 * eg_mat_fft(pp, qq - 1) - 0.06944444444444444 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(3, 1) = 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 2) - 0.03472222222222222 * eg_mat_fft(pp + 2, qq - 1) - 0.03472222222222222 * eg_mat_fft(pp - 2, qq + 1) + 0.06944444444444444 * eg_mat_fft(pp - 1, qq + 1) - 0.06944444444444444 * eg_mat_fft(pp + 1, qq + 1) + 0.03472222222222222 * eg_mat_fft(pp + 2, qq + 1) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 2) + 0.03472222222222222 * eg_mat_fft(pp - 2, qq - 1) - 0.06944444444444444 * eg_mat_fft(pp - 1, qq - 1) + 0.06944444444444444 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(4, 1) = 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 2) - 0.001736111111111111 * eg_mat_fft(pp - 2, qq - 2) - 0.01736111111111111 * eg_mat_fft(pp + 2, qq - 1) + 0.01736111111111111 * eg_mat_fft(pp - 2, qq + 1) - 0.06944444444444444 * eg_mat_fft(pp - 1, qq + 1) - 0.01041666666666667 * eg_mat_fft(pp, qq - 2) + 0.1041666666666667 * eg_mat_fft(pp, qq + 1) - 0.06944444444444444 * eg_mat_fft(pp + 1, qq + 1) + 0.01736111111111111 * eg_mat_fft(pp + 2, qq + 1) + 0.001736111111111111 * eg_mat_fft(pp - 2, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 2) + 0.01041666666666667 * eg_mat_fft(pp, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 2) + 0.001736111111111111 * eg_mat_fft(pp + 2, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq - 2) - 0.001736111111111111 * eg_mat_fft(pp + 2, qq - 2) - 0.01736111111111111 * eg_mat_fft(pp - 2, qq - 1) + 0.06944444444444444 * eg_mat_fft(pp - 1, qq - 1) - 0.1041666666666667 * eg_mat_fft(pp, qq - 1) + 0.06944444444444444 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(5, 1) = 0.0003472222222222222 * eg_mat_fft(pp - 2, qq - 2) - 0.001736111111111111 * eg_mat_fft(pp - 1, qq - 2) + 0.01736111111111111 * eg_mat_fft(pp + 2, qq - 1) - 0.003472222222222222 * eg_mat_fft(pp + 3, qq - 1) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 1) + 0.01736111111111111 * eg_mat_fft(pp - 1, qq + 1) + 0.003472222222222222 * eg_mat_fft(pp, qq - 2) - 0.03472222222222222 * eg_mat_fft(pp, qq + 1) + 0.03472222222222222 * eg_mat_fft(pp + 1, qq + 1) - 0.01736111111111111 * eg_mat_fft(pp + 2, qq + 1) + 0.003472222222222222 * eg_mat_fft(pp + 3, qq + 1) - 0.0003472222222222222 * eg_mat_fft(pp - 2, qq + 2) + 0.001736111111111111 * eg_mat_fft(pp - 1, qq + 2) - 0.003472222222222222 * eg_mat_fft(pp, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 1, qq + 2) - 0.001736111111111111 * eg_mat_fft(pp + 2, qq + 2) + 0.0003472222222222222 * eg_mat_fft(pp + 3, qq + 2) - 0.003472222222222222 * eg_mat_fft(pp + 1, qq - 2) + 0.001736111111111111 * eg_mat_fft(pp + 2, qq - 2) - 0.0003472222222222222 * eg_mat_fft(pp + 3, qq - 2) + 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 1) - 0.01736111111111111 * eg_mat_fft(pp - 1, qq - 1) + 0.03472222222222222 * eg_mat_fft(pp, qq - 1) - 0.03472222222222222 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 2) = 0.0006944444444444444 * eg_mat_fft(pp - 2, qq - 2) + 0.01805555555555556 * eg_mat_fft(pp - 1, qq - 2) + 0.001388888888888889 * eg_mat_fft(pp + 2, qq - 1) - 0.004166666666666667 * eg_mat_fft(pp - 2, qq) - 0.1083333333333333 * eg_mat_fft(pp - 1, qq) - 0.275 * eg_mat_fft(pp, qq) - 0.1083333333333333 * eg_mat_fft(pp + 1, qq) - 0.004166666666666667 * eg_mat_fft(pp + 2, qq) + 0.001388888888888889 * eg_mat_fft(pp - 2, qq + 1) + 0.03611111111111111 * eg_mat_fft(pp - 1, qq + 1) + 0.04583333333333333 * eg_mat_fft(pp, qq - 2) + 0.09166666666666667 * eg_mat_fft(pp, qq + 1) + 0.03611111111111111 * eg_mat_fft(pp + 1, qq + 1) + 0.001388888888888889 * eg_mat_fft(pp + 2, qq + 1) + 0.0006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.01805555555555556 * eg_mat_fft(pp - 1, qq + 2) + 0.04583333333333333 * eg_mat_fft(pp, qq + 2) + 0.01805555555555556 * eg_mat_fft(pp + 1, qq + 2) + 0.0006944444444444444 * eg_mat_fft(pp + 2, qq + 2) + 0.01805555555555556 * eg_mat_fft(pp + 1, qq - 2) + 0.0006944444444444444 * eg_mat_fft(pp + 2, qq - 2) + 0.001388888888888889 * eg_mat_fft(pp - 2, qq - 1) + 0.03611111111111111 * eg_mat_fft(pp - 1, qq - 1) + 0.09166666666666667 * eg_mat_fft(pp, qq - 1) + 0.03611111111111111 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 2) = 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 1) - 0.03472222222222222 * eg_mat_fft(pp - 1, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 2) + 0.02083333333333333 * eg_mat_fft(pp - 2, qq) + 0.2083333333333333 * eg_mat_fft(pp - 1, qq) - 0.2083333333333333 * eg_mat_fft(pp + 1, qq) - 0.02083333333333333 * eg_mat_fft(pp + 2, qq) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 1) - 0.06944444444444444 * eg_mat_fft(pp - 1, qq + 1) + 0.06944444444444444 * eg_mat_fft(pp + 1, qq + 1) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 1) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 2) - 0.03472222222222222 * eg_mat_fft(pp - 1, qq + 2) + 0.03472222222222222 * eg_mat_fft(pp + 1, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) + 0.03472222222222222 * eg_mat_fft(pp + 1, qq - 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq - 1) - 0.06944444444444444 * eg_mat_fft(pp - 1, qq - 1) + 0.06944444444444444 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(2, 2) = 0.006944444444444444 * eg_mat_fft(pp - 2, qq - 2) + 0.01388888888888889 * eg_mat_fft(pp - 1, qq - 2) + 0.01388888888888889 * eg_mat_fft(pp + 2, qq - 1) - 0.04166666666666667 * eg_mat_fft(pp - 2, qq) - 0.08333333333333333 * eg_mat_fft(pp - 1, qq) + 0.25 * eg_mat_fft(pp, qq) - 0.08333333333333333 * eg_mat_fft(pp + 1, qq) - 0.04166666666666667 * eg_mat_fft(pp + 2, qq) + 0.01388888888888889 * eg_mat_fft(pp - 2, qq + 1) + 0.02777777777777778 * eg_mat_fft(pp - 1, qq + 1) - 0.04166666666666667 * eg_mat_fft(pp, qq - 2) - 0.08333333333333333 * eg_mat_fft(pp, qq + 1) + 0.02777777777777778 * eg_mat_fft(pp + 1, qq + 1) + 0.01388888888888889 * eg_mat_fft(pp + 2, qq + 1) + 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.01388888888888889 * eg_mat_fft(pp - 1, qq + 2) - 0.04166666666666667 * eg_mat_fft(pp, qq + 2) + 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 2) + 0.01388888888888889 * eg_mat_fft(pp + 1, qq - 2) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 2) + 0.01388888888888889 * eg_mat_fft(pp - 2, qq - 1) + 0.02777777777777778 * eg_mat_fft(pp - 1, qq - 1) - 0.08333333333333333 * eg_mat_fft(pp, qq - 1) + 0.02777777777777778 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(3, 2) = 0.01388888888888889 * eg_mat_fft(pp - 1, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq - 2) + 0.01388888888888889 * eg_mat_fft(pp + 2, qq - 1) + 0.04166666666666667 * eg_mat_fft(pp - 2, qq) - 0.08333333333333333 * eg_mat_fft(pp - 1, qq) + 0.08333333333333333 * eg_mat_fft(pp + 1, qq) - 0.04166666666666667 * eg_mat_fft(pp + 2, qq) - 0.01388888888888889 * eg_mat_fft(pp - 2, qq + 1) + 0.02777777777777778 * eg_mat_fft(pp - 1, qq + 1) - 0.02777777777777778 * eg_mat_fft(pp + 1, qq + 1) + 0.01388888888888889 * eg_mat_fft(pp + 2, qq + 1) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.01388888888888889 * eg_mat_fft(pp - 1, qq + 2) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 2) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq - 2) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 2) - 0.01388888888888889 * eg_mat_fft(pp - 2, qq - 1) + 0.02777777777777778 * eg_mat_fft(pp - 1, qq - 1) - 0.02777777777777778 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(4, 2) = 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 2) - 0.01388888888888889 * eg_mat_fft(pp - 1, qq - 2) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 1) - 0.02083333333333333 * eg_mat_fft(pp - 2, qq) + 0.08333333333333333 * eg_mat_fft(pp - 1, qq) - 0.125 * eg_mat_fft(pp, qq) + 0.08333333333333333 * eg_mat_fft(pp + 1, qq) - 0.02083333333333333 * eg_mat_fft(pp + 2, qq) + 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 1) - 0.02777777777777778 * eg_mat_fft(pp - 1, qq + 1) + 0.02083333333333333 * eg_mat_fft(pp, qq - 2) + 0.04166666666666667 * eg_mat_fft(pp, qq + 1) - 0.02777777777777778 * eg_mat_fft(pp + 1, qq + 1) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 1) + 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 2) - 0.01388888888888889 * eg_mat_fft(pp - 1, qq + 2) + 0.02083333333333333 * eg_mat_fft(pp, qq + 2) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq - 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 2) + 0.006944444444444444 * eg_mat_fft(pp - 2, qq - 1) - 0.02777777777777778 * eg_mat_fft(pp - 1, qq - 1) + 0.04166666666666667 * eg_mat_fft(pp, qq - 1) - 0.02777777777777778 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(5, 2) = 0.003472222222222222 * eg_mat_fft(pp - 1, qq - 2) - 0.0006944444444444444 * eg_mat_fft(pp - 2, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 1) + 0.001388888888888889 * eg_mat_fft(pp + 3, qq - 1) + 0.004166666666666667 * eg_mat_fft(pp - 2, qq) - 0.02083333333333333 * eg_mat_fft(pp - 1, qq) + 0.04166666666666667 * eg_mat_fft(pp, qq) - 0.04166666666666667 * eg_mat_fft(pp + 1, qq) + 0.02083333333333333 * eg_mat_fft(pp + 2, qq) - 0.004166666666666667 * eg_mat_fft(pp + 3, qq) - 0.001388888888888889 * eg_mat_fft(pp - 2, qq + 1) + 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 1) - 0.006944444444444444 * eg_mat_fft(pp, qq - 2) - 0.01388888888888889 * eg_mat_fft(pp, qq + 1) + 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 1) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 1) + 0.001388888888888889 * eg_mat_fft(pp + 3, qq + 1) - 0.0006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp - 1, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 2) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) + 0.0006944444444444444 * eg_mat_fft(pp + 3, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 2) + 0.0006944444444444444 * eg_mat_fft(pp + 3, qq - 2) - 0.001388888888888889 * eg_mat_fft(pp - 2, qq - 1) + 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 1) - 0.01388888888888889 * eg_mat_fft(pp, qq - 1) + 0.01388888888888889 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 3) = 0.001388888888888889 * eg_mat_fft(pp + 2, qq - 1) - 0.01805555555555556 * eg_mat_fft(pp - 1, qq - 2) - 0.0006944444444444444 * eg_mat_fft(pp - 2, qq - 2) - 0.001388888888888889 * eg_mat_fft(pp - 2, qq + 1) - 0.03611111111111111 * eg_mat_fft(pp - 1, qq + 1) - 0.04583333333333333 * eg_mat_fft(pp, qq - 2) - 0.09166666666666667 * eg_mat_fft(pp, qq + 1) - 0.03611111111111111 * eg_mat_fft(pp + 1, qq + 1) - 0.001388888888888889 * eg_mat_fft(pp + 2, qq + 1) + 0.0006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.01805555555555556 * eg_mat_fft(pp - 1, qq + 2) + 0.04583333333333333 * eg_mat_fft(pp, qq + 2) + 0.01805555555555556 * eg_mat_fft(pp + 1, qq + 2) + 0.0006944444444444444 * eg_mat_fft(pp + 2, qq + 2) - 0.01805555555555556 * eg_mat_fft(pp + 1, qq - 2) - 0.0006944444444444444 * eg_mat_fft(pp + 2, qq - 2) + 0.001388888888888889 * eg_mat_fft(pp - 2, qq - 1) + 0.03611111111111111 * eg_mat_fft(pp - 1, qq - 1) + 0.09166666666666667 * eg_mat_fft(pp, qq - 1) + 0.03611111111111111 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 3) = 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 2) + 0.03472222222222222 * eg_mat_fft(pp - 1, qq - 2) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 1) + 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 1) + 0.06944444444444444 * eg_mat_fft(pp - 1, qq + 1) - 0.06944444444444444 * eg_mat_fft(pp + 1, qq + 1) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 1) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 2) - 0.03472222222222222 * eg_mat_fft(pp - 1, qq + 2) + 0.03472222222222222 * eg_mat_fft(pp + 1, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) - 0.03472222222222222 * eg_mat_fft(pp + 1, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq - 1) - 0.06944444444444444 * eg_mat_fft(pp - 1, qq - 1) + 0.06944444444444444 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(2, 3) = 0.01388888888888889 * eg_mat_fft(pp + 2, qq - 1) - 0.01388888888888889 * eg_mat_fft(pp - 1, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq - 2) - 0.01388888888888889 * eg_mat_fft(pp - 2, qq + 1) - 0.02777777777777778 * eg_mat_fft(pp - 1, qq + 1) + 0.04166666666666667 * eg_mat_fft(pp, qq - 2) + 0.08333333333333333 * eg_mat_fft(pp, qq + 1) - 0.02777777777777778 * eg_mat_fft(pp + 1, qq + 1) - 0.01388888888888889 * eg_mat_fft(pp + 2, qq + 1) + 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.01388888888888889 * eg_mat_fft(pp - 1, qq + 2) - 0.04166666666666667 * eg_mat_fft(pp, qq + 2) + 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 2) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 2) + 0.01388888888888889 * eg_mat_fft(pp - 2, qq - 1) + 0.02777777777777778 * eg_mat_fft(pp - 1, qq - 1) - 0.08333333333333333 * eg_mat_fft(pp, qq - 1) + 0.02777777777777778 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(3, 3) = 0.006944444444444444 * eg_mat_fft(pp - 2, qq - 2) - 0.01388888888888889 * eg_mat_fft(pp - 1, qq - 2) + 0.01388888888888889 * eg_mat_fft(pp + 2, qq - 1) + 0.01388888888888889 * eg_mat_fft(pp - 2, qq + 1) - 0.02777777777777778 * eg_mat_fft(pp - 1, qq + 1) + 0.02777777777777778 * eg_mat_fft(pp + 1, qq + 1) - 0.01388888888888889 * eg_mat_fft(pp + 2, qq + 1) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.01388888888888889 * eg_mat_fft(pp - 1, qq + 2) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 2) + 0.01388888888888889 * eg_mat_fft(pp + 1, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 2) - 0.01388888888888889 * eg_mat_fft(pp - 2, qq - 1) + 0.02777777777777778 * eg_mat_fft(pp - 1, qq - 1) - 0.02777777777777778 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(4, 3) = 0.01388888888888889 * eg_mat_fft(pp - 1, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 2) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 1) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 1) + 0.02777777777777778 * eg_mat_fft(pp - 1, qq + 1) - 0.02083333333333333 * eg_mat_fft(pp, qq - 2) - 0.04166666666666667 * eg_mat_fft(pp, qq + 1) + 0.02777777777777778 * eg_mat_fft(pp + 1, qq + 1) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 1) + 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 2) - 0.01388888888888889 * eg_mat_fft(pp - 1, qq + 2) + 0.02083333333333333 * eg_mat_fft(pp, qq + 2) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) + 0.01388888888888889 * eg_mat_fft(pp + 1, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 2) + 0.006944444444444444 * eg_mat_fft(pp - 2, qq - 1) - 0.02777777777777778 * eg_mat_fft(pp - 1, qq - 1) + 0.04166666666666667 * eg_mat_fft(pp, qq - 1) - 0.02777777777777778 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(5, 3) = 0.0006944444444444444 * eg_mat_fft(pp - 2, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp - 1, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 1) + 0.001388888888888889 * eg_mat_fft(pp + 3, qq - 1) + 0.001388888888888889 * eg_mat_fft(pp - 2, qq + 1) - 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 1) + 0.006944444444444444 * eg_mat_fft(pp, qq - 2) + 0.01388888888888889 * eg_mat_fft(pp, qq + 1) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 1) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 1) - 0.001388888888888889 * eg_mat_fft(pp + 3, qq + 1) - 0.0006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp - 1, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 2) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) + 0.0006944444444444444 * eg_mat_fft(pp + 3, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq - 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 2) - 0.0006944444444444444 * eg_mat_fft(pp + 3, qq - 2) - 0.001388888888888889 * eg_mat_fft(pp - 2, qq - 1) + 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 1) - 0.01388888888888889 * eg_mat_fft(pp, qq - 1) + 0.01388888888888889 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 4) = 0.0003472222222222222 * eg_mat_fft(pp - 2, qq - 2) + 0.009027777777777778 * eg_mat_fft(pp - 1, qq - 2) - 0.001388888888888889 * eg_mat_fft(pp + 2, qq - 1) + 0.002083333333333333 * eg_mat_fft(pp - 2, qq) + 0.05416666666666667 * eg_mat_fft(pp - 1, qq) + 0.1375 * eg_mat_fft(pp, qq) + 0.05416666666666667 * eg_mat_fft(pp + 1, qq) + 0.002083333333333333 * eg_mat_fft(pp + 2, qq) - 0.001388888888888889 * eg_mat_fft(pp - 2, qq + 1) - 0.03611111111111111 * eg_mat_fft(pp - 1, qq + 1) + 0.02291666666666667 * eg_mat_fft(pp, qq - 2) - 0.09166666666666667 * eg_mat_fft(pp, qq + 1) - 0.03611111111111111 * eg_mat_fft(pp + 1, qq + 1) - 0.001388888888888889 * eg_mat_fft(pp + 2, qq + 1) + 0.0003472222222222222 * eg_mat_fft(pp - 2, qq + 2) + 0.009027777777777778 * eg_mat_fft(pp - 1, qq + 2) + 0.02291666666666667 * eg_mat_fft(pp, qq + 2) + 0.009027777777777778 * eg_mat_fft(pp + 1, qq + 2) + 0.0003472222222222222 * eg_mat_fft(pp + 2, qq + 2) + 0.009027777777777778 * eg_mat_fft(pp + 1, qq - 2) + 0.0003472222222222222 * eg_mat_fft(pp + 2, qq - 2) - 0.001388888888888889 * eg_mat_fft(pp - 2, qq - 1) - 0.03611111111111111 * eg_mat_fft(pp - 1, qq - 1) - 0.09166666666666667 * eg_mat_fft(pp, qq - 1) - 0.03611111111111111 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 4) = 0.1041666666666667 * eg_mat_fft(pp + 1, qq) - 0.01736111111111111 * eg_mat_fft(pp - 1, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 1) - 0.01041666666666667 * eg_mat_fft(pp - 2, qq) - 0.1041666666666667 * eg_mat_fft(pp - 1, qq) - 0.001736111111111111 * eg_mat_fft(pp - 2, qq - 2) + 0.01041666666666667 * eg_mat_fft(pp + 2, qq) + 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 1) + 0.06944444444444444 * eg_mat_fft(pp - 1, qq + 1) - 0.06944444444444444 * eg_mat_fft(pp + 1, qq + 1) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 1) - 0.001736111111111111 * eg_mat_fft(pp - 2, qq + 2) - 0.01736111111111111 * eg_mat_fft(pp - 1, qq + 2) + 0.01736111111111111 * eg_mat_fft(pp + 1, qq + 2) + 0.001736111111111111 * eg_mat_fft(pp + 2, qq + 2) + 0.01736111111111111 * eg_mat_fft(pp + 1, qq - 2) + 0.001736111111111111 * eg_mat_fft(pp + 2, qq - 2) + 0.006944444444444444 * eg_mat_fft(pp - 2, qq - 1) + 0.06944444444444444 * eg_mat_fft(pp - 1, qq - 1) - 0.06944444444444444 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(2, 4) = 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 2) + 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 2) - 0.01388888888888889 * eg_mat_fft(pp + 2, qq - 1) + 0.02083333333333333 * eg_mat_fft(pp - 2, qq) + 0.04166666666666667 * eg_mat_fft(pp - 1, qq) - 0.125 * eg_mat_fft(pp, qq) + 0.04166666666666667 * eg_mat_fft(pp + 1, qq) + 0.02083333333333333 * eg_mat_fft(pp + 2, qq) - 0.01388888888888889 * eg_mat_fft(pp - 2, qq + 1) - 0.02777777777777778 * eg_mat_fft(pp - 1, qq + 1) - 0.02083333333333333 * eg_mat_fft(pp, qq - 2) + 0.08333333333333333 * eg_mat_fft(pp, qq + 1) - 0.02777777777777778 * eg_mat_fft(pp + 1, qq + 1) - 0.01388888888888889 * eg_mat_fft(pp + 2, qq + 1) + 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 2) - 0.02083333333333333 * eg_mat_fft(pp, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq - 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 2) - 0.01388888888888889 * eg_mat_fft(pp - 2, qq - 1) - 0.02777777777777778 * eg_mat_fft(pp - 1, qq - 1) + 0.08333333333333333 * eg_mat_fft(pp, qq - 1) - 0.02777777777777778 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(3, 4) = 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 2) - 0.01388888888888889 * eg_mat_fft(pp + 2, qq - 1) - 0.02083333333333333 * eg_mat_fft(pp - 2, qq) + 0.04166666666666667 * eg_mat_fft(pp - 1, qq) - 0.04166666666666667 * eg_mat_fft(pp + 1, qq) + 0.02083333333333333 * eg_mat_fft(pp + 2, qq) + 0.01388888888888889 * eg_mat_fft(pp - 2, qq + 1) - 0.02777777777777778 * eg_mat_fft(pp - 1, qq + 1) + 0.02777777777777778 * eg_mat_fft(pp + 1, qq + 1) - 0.01388888888888889 * eg_mat_fft(pp + 2, qq + 1) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq - 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 2) + 0.01388888888888889 * eg_mat_fft(pp - 2, qq - 1) - 0.02777777777777778 * eg_mat_fft(pp - 1, qq - 1) + 0.02777777777777778 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(4, 4) = 0.001736111111111111 * eg_mat_fft(pp - 2, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 1) + 0.01041666666666667 * eg_mat_fft(pp - 2, qq) - 0.04166666666666667 * eg_mat_fft(pp - 1, qq) + 0.0625 * eg_mat_fft(pp, qq) - 0.04166666666666667 * eg_mat_fft(pp + 1, qq) + 0.01041666666666667 * eg_mat_fft(pp + 2, qq) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 1) + 0.02777777777777778 * eg_mat_fft(pp - 1, qq + 1) + 0.01041666666666667 * eg_mat_fft(pp, qq - 2) - 0.04166666666666667 * eg_mat_fft(pp, qq + 1) + 0.02777777777777778 * eg_mat_fft(pp + 1, qq + 1) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 1) + 0.001736111111111111 * eg_mat_fft(pp - 2, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 2) + 0.01041666666666667 * eg_mat_fft(pp, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 2) + 0.001736111111111111 * eg_mat_fft(pp + 2, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq - 2) + 0.001736111111111111 * eg_mat_fft(pp + 2, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq - 1) + 0.02777777777777778 * eg_mat_fft(pp - 1, qq - 1) - 0.04166666666666667 * eg_mat_fft(pp, qq - 1) + 0.02777777777777778 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(5, 4) = 0.001736111111111111 * eg_mat_fft(pp - 1, qq - 2) - 0.0003472222222222222 * eg_mat_fft(pp - 2, qq - 2) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 1) - 0.001388888888888889 * eg_mat_fft(pp + 3, qq - 1) - 0.002083333333333333 * eg_mat_fft(pp - 2, qq) + 0.01041666666666667 * eg_mat_fft(pp - 1, qq) - 0.02083333333333333 * eg_mat_fft(pp, qq) + 0.02083333333333333 * eg_mat_fft(pp + 1, qq) - 0.01041666666666667 * eg_mat_fft(pp + 2, qq) + 0.002083333333333333 * eg_mat_fft(pp + 3, qq) + 0.001388888888888889 * eg_mat_fft(pp - 2, qq + 1) - 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 1) - 0.003472222222222222 * eg_mat_fft(pp, qq - 2) + 0.01388888888888889 * eg_mat_fft(pp, qq + 1) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 1) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 1) - 0.001388888888888889 * eg_mat_fft(pp + 3, qq + 1) - 0.0003472222222222222 * eg_mat_fft(pp - 2, qq + 2) + 0.001736111111111111 * eg_mat_fft(pp - 1, qq + 2) - 0.003472222222222222 * eg_mat_fft(pp, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 1, qq + 2) - 0.001736111111111111 * eg_mat_fft(pp + 2, qq + 2) + 0.0003472222222222222 * eg_mat_fft(pp + 3, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 1, qq - 2) - 0.001736111111111111 * eg_mat_fft(pp + 2, qq - 2) + 0.0003472222222222222 * eg_mat_fft(pp + 3, qq - 2) + 0.001388888888888889 * eg_mat_fft(pp - 2, qq - 1) - 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 1) + 0.01388888888888889 * eg_mat_fft(pp, qq - 1) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 5) = 0.0003472222222222222 * eg_mat_fft(pp + 2, qq - 1) - 0.001805555555555556 * eg_mat_fft(pp - 1, qq - 2) - 0.00006944444444444444 * eg_mat_fft(pp - 2, qq - 2) - 0.0006944444444444444 * eg_mat_fft(pp - 2, qq) - 0.01805555555555556 * eg_mat_fft(pp - 1, qq) - 0.04583333333333333 * eg_mat_fft(pp, qq) - 0.01805555555555556 * eg_mat_fft(pp + 1, qq) - 0.0006944444444444444 * eg_mat_fft(pp + 2, qq) + 0.0006944444444444444 * eg_mat_fft(pp - 2, qq + 1) + 0.01805555555555556 * eg_mat_fft(pp - 1, qq + 1) - 0.004583333333333333 * eg_mat_fft(pp, qq - 2) + 0.04583333333333333 * eg_mat_fft(pp, qq + 1) + 0.01805555555555556 * eg_mat_fft(pp + 1, qq + 1) + 0.0006944444444444444 * eg_mat_fft(pp + 2, qq + 1) - 0.0003472222222222222 * eg_mat_fft(pp - 2, qq + 2) - 0.009027777777777778 * eg_mat_fft(pp - 1, qq + 2) - 0.02291666666666667 * eg_mat_fft(pp, qq + 2) - 0.009027777777777778 * eg_mat_fft(pp + 1, qq + 2) - 0.0003472222222222222 * eg_mat_fft(pp + 2, qq + 2) - 0.001805555555555556 * eg_mat_fft(pp + 1, qq - 2) + 0.00006944444444444444 * eg_mat_fft(pp - 2, qq + 3) + 0.001805555555555556 * eg_mat_fft(pp - 1, qq + 3) + 0.004583333333333333 * eg_mat_fft(pp, qq + 3) + 0.001805555555555556 * eg_mat_fft(pp + 1, qq + 3) + 0.00006944444444444444 * eg_mat_fft(pp + 2, qq + 3) - 0.00006944444444444444 * eg_mat_fft(pp + 2, qq - 2) + 0.0003472222222222222 * eg_mat_fft(pp - 2, qq - 1) + 0.009027777777777778 * eg_mat_fft(pp - 1, qq - 1) + 0.02291666666666667 * eg_mat_fft(pp, qq - 1) + 0.009027777777777778 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 5) = 0.0003472222222222222 * eg_mat_fft(pp - 2, qq - 2) + 0.003472222222222222 * eg_mat_fft(pp - 1, qq - 2) + 0.001736111111111111 * eg_mat_fft(pp + 2, qq - 1) + 0.003472222222222222 * eg_mat_fft(pp - 2, qq) + 0.03472222222222222 * eg_mat_fft(pp - 1, qq) - 0.03472222222222222 * eg_mat_fft(pp + 1, qq) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 1) - 0.03472222222222222 * eg_mat_fft(pp - 1, qq + 1) + 0.03472222222222222 * eg_mat_fft(pp + 1, qq + 1) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 1) + 0.001736111111111111 * eg_mat_fft(pp - 2, qq + 2) + 0.01736111111111111 * eg_mat_fft(pp - 1, qq + 2) - 0.01736111111111111 * eg_mat_fft(pp + 1, qq + 2) - 0.001736111111111111 * eg_mat_fft(pp + 2, qq + 2) - 0.003472222222222222 * eg_mat_fft(pp + 1, qq - 2) - 0.0003472222222222222 * eg_mat_fft(pp - 2, qq + 3) - 0.003472222222222222 * eg_mat_fft(pp - 1, qq + 3) + 0.003472222222222222 * eg_mat_fft(pp + 1, qq + 3) + 0.0003472222222222222 * eg_mat_fft(pp + 2, qq + 3) - 0.0003472222222222222 * eg_mat_fft(pp + 2, qq - 2) - 0.001736111111111111 * eg_mat_fft(pp - 2, qq - 1) - 0.01736111111111111 * eg_mat_fft(pp - 1, qq - 1) + 0.01736111111111111 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(2, 5) = 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 1) - 0.001388888888888889 * eg_mat_fft(pp - 1, qq - 2) - 0.0006944444444444444 * eg_mat_fft(pp - 2, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq) - 0.01388888888888889 * eg_mat_fft(pp - 1, qq) + 0.04166666666666667 * eg_mat_fft(pp, qq) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq) + 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 1) + 0.01388888888888889 * eg_mat_fft(pp - 1, qq + 1) + 0.004166666666666667 * eg_mat_fft(pp, qq - 2) - 0.04166666666666667 * eg_mat_fft(pp, qq + 1) + 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 1) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 1) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 2) + 0.02083333333333333 * eg_mat_fft(pp, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 2) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) - 0.001388888888888889 * eg_mat_fft(pp + 1, qq - 2) + 0.0006944444444444444 * eg_mat_fft(pp - 2, qq + 3) + 0.001388888888888889 * eg_mat_fft(pp - 1, qq + 3) - 0.004166666666666667 * eg_mat_fft(pp, qq + 3) + 0.001388888888888889 * eg_mat_fft(pp + 1, qq + 3) + 0.0006944444444444444 * eg_mat_fft(pp + 2, qq + 3) - 0.0006944444444444444 * eg_mat_fft(pp + 2, qq - 2) + 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 1) + 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 1) - 0.02083333333333333 * eg_mat_fft(pp, qq - 1) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(3, 5) = 0.0006944444444444444 * eg_mat_fft(pp - 2, qq - 2) - 0.001388888888888889 * eg_mat_fft(pp - 1, qq - 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 1) + 0.006944444444444444 * eg_mat_fft(pp - 2, qq) - 0.01388888888888889 * eg_mat_fft(pp - 1, qq) + 0.01388888888888889 * eg_mat_fft(pp + 1, qq) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 1) + 0.01388888888888889 * eg_mat_fft(pp - 1, qq + 1) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 1) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 1) + 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 2) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) + 0.001388888888888889 * eg_mat_fft(pp + 1, qq - 2) - 0.0006944444444444444 * eg_mat_fft(pp - 2, qq + 3) + 0.001388888888888889 * eg_mat_fft(pp - 1, qq + 3) - 0.001388888888888889 * eg_mat_fft(pp + 1, qq + 3) + 0.0006944444444444444 * eg_mat_fft(pp + 2, qq + 3) - 0.0006944444444444444 * eg_mat_fft(pp + 2, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 1) + 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 1) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(4, 5) = 0.001388888888888889 * eg_mat_fft(pp - 1, qq - 2) - 0.0003472222222222222 * eg_mat_fft(pp - 2, qq - 2) + 0.001736111111111111 * eg_mat_fft(pp + 2, qq - 1) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq) + 0.01388888888888889 * eg_mat_fft(pp - 1, qq) - 0.02083333333333333 * eg_mat_fft(pp, qq) + 0.01388888888888889 * eg_mat_fft(pp + 1, qq) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq) + 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 1) - 0.01388888888888889 * eg_mat_fft(pp - 1, qq + 1) - 0.002083333333333333 * eg_mat_fft(pp, qq - 2) + 0.02083333333333333 * eg_mat_fft(pp, qq + 1) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 1) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 1) - 0.001736111111111111 * eg_mat_fft(pp - 2, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 2) - 0.01041666666666667 * eg_mat_fft(pp, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 2) - 0.001736111111111111 * eg_mat_fft(pp + 2, qq + 2) + 0.001388888888888889 * eg_mat_fft(pp + 1, qq - 2) + 0.0003472222222222222 * eg_mat_fft(pp - 2, qq + 3) - 0.001388888888888889 * eg_mat_fft(pp - 1, qq + 3) + 0.002083333333333333 * eg_mat_fft(pp, qq + 3) - 0.001388888888888889 * eg_mat_fft(pp + 1, qq + 3) + 0.0003472222222222222 * eg_mat_fft(pp + 2, qq + 3) - 0.0003472222222222222 * eg_mat_fft(pp + 2, qq - 2) + 0.001736111111111111 * eg_mat_fft(pp - 2, qq - 1) - 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 1) + 0.01041666666666667 * eg_mat_fft(pp, qq - 1) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq - 1);
			interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(5, 5) = 0.00006944444444444444 * eg_mat_fft(pp - 2, qq - 2) - 0.0003472222222222222 * eg_mat_fft(pp - 1, qq - 2) - 0.001736111111111111 * eg_mat_fft(pp + 2, qq - 1) + 0.0003472222222222222 * eg_mat_fft(pp + 3, qq - 1) + 0.0006944444444444444 * eg_mat_fft(pp - 2, qq) - 0.003472222222222222 * eg_mat_fft(pp - 1, qq) + 0.006944444444444444 * eg_mat_fft(pp, qq) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq) - 0.0006944444444444444 * eg_mat_fft(pp + 3, qq) - 0.0006944444444444444 * eg_mat_fft(pp - 2, qq + 1) + 0.003472222222222222 * eg_mat_fft(pp - 1, qq + 1) + 0.0006944444444444444 * eg_mat_fft(pp, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp, qq + 1) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 1) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 1) + 0.0006944444444444444 * eg_mat_fft(pp + 3, qq + 1) + 0.0003472222222222222 * eg_mat_fft(pp - 2, qq + 2) - 0.001736111111111111 * eg_mat_fft(pp - 1, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp, qq + 2) - 0.003472222222222222 * eg_mat_fft(pp + 1, qq + 2) + 0.001736111111111111 * eg_mat_fft(pp + 2, qq + 2) - 0.0003472222222222222 * eg_mat_fft(pp + 3, qq + 2) - 0.0006944444444444444 * eg_mat_fft(pp + 1, qq - 2) - 0.00006944444444444444 * eg_mat_fft(pp - 2, qq + 3) + 0.0003472222222222222 * eg_mat_fft(pp - 1, qq + 3) - 0.0006944444444444444 * eg_mat_fft(pp, qq + 3) + 0.0006944444444444444 * eg_mat_fft(pp + 1, qq + 3) - 0.0003472222222222222 * eg_mat_fft(pp + 2, qq + 3) + 0.00006944444444444444 * eg_mat_fft(pp + 3, qq + 3) + 0.0003472222222222222 * eg_mat_fft(pp + 2, qq - 2) - 0.00006944444444444444 * eg_mat_fft(pp + 3, qq - 2) - 0.0003472222222222222 * eg_mat_fft(pp - 2, qq - 1) + 0.001736111111111111 * eg_mat_fft(pp - 1, qq - 1) - 0.003472222222222222 * eg_mat_fft(pp, qq - 1) + 0.003472222222222222 * eg_mat_fft(pp + 1, qq - 1);

			interpcoef_mat.eg_mat[pp][qq].valid = true;
			interpcoef_mat.valid_mat[pp][qq] = true;

		}
		break;
		}
	}
	void Image2D::process_fft_on_rows_tbb(float* fft_data, const float* base_rows_value, int rows, int cols)
	{
		IppsDFTSpec_C_32fc* pDFTSpec = 0;
		Ipp8u* pDFTInitBuf;
		int sizeDFTSpec, sizeDFTInitBuf, sizeDFTWorkBuf;
		ippsDFTGetSize_C_32fc(cols, IPP_FFT_NODIV_BY_ANY,
			ippAlgHintFast, &sizeDFTSpec, &sizeDFTInitBuf, &sizeDFTWorkBuf);

		// Alloc DFT buffers
		pDFTSpec = (IppsDFTSpec_C_32fc*)ippsMalloc_8u(sizeDFTSpec);
		pDFTInitBuf = ippsMalloc_8u(sizeDFTInitBuf);

		// Initialize DFT
		ippsDFTInit_C_32fc(cols, IPP_FFT_NODIV_BY_ANY,
			ippAlgHintFast, pDFTSpec, pDFTInitBuf);
		if (pDFTInitBuf) ippFree(pDFTInitBuf);

		tbb::parallel_for(tbb::blocked_range<int>(0, rows), [&](const tbb::blocked_range<int>& r) {
			for (int row = r.begin(); row < r.end(); ++row) {
				Ipp32fc* src = ippsMalloc_32fc(cols);
				Ipp32fc* dst = ippsMalloc_32fc(cols);

				Ipp8u* pDFTWorkBuf;
				pDFTWorkBuf = ippsMalloc_8u(sizeDFTWorkBuf);
				for (int col = 0; col < cols; ++col) {
					src[col].re = fft_data[col * rows + row];
					src[col].im = 0.0f;
				}
				ippsDFTFwd_CToC_32fc(src, dst, pDFTSpec, pDFTWorkBuf);  // DFT Forward Transformation
				
				for (int i = 0; i < cols; ++i) {
					dst[i].re /= base_rows_value[i];
					dst[i].im /= base_rows_value[i];
				}

				ippsDFTInv_CToC_32fc(dst, src, pDFTSpec, pDFTWorkBuf);  // Inverse DFT

				for (int col = 0; col < cols; ++col) {
					fft_data[col * rows + row] = src[col].re;
				}

				ippsFree(src);
				ippsFree(dst);
				if (pDFTWorkBuf) ippFree(pDFTWorkBuf);
			}
			});
		if (pDFTSpec) ippFree(pDFTSpec);
	}
	void Image2D::process_fft_on_cols_tbb(float* fft_data, const float* base_cols_value, int rows, int cols)
	{

		IppsDFTSpec_C_32fc* pDFTSpec = 0;
		Ipp8u* pDFTInitBuf;
		int sizeDFTSpec, sizeDFTInitBuf, sizeDFTWorkBuf;
		ippsDFTGetSize_C_32fc(rows, IPP_FFT_NODIV_BY_ANY,
			ippAlgHintFast, &sizeDFTSpec, &sizeDFTInitBuf, &sizeDFTWorkBuf);

		// Alloc DFT buffers
		pDFTSpec = (IppsDFTSpec_C_32fc*)ippsMalloc_8u(sizeDFTSpec);
		pDFTInitBuf = ippsMalloc_8u(sizeDFTInitBuf);

		// Initialize DFT
		ippsDFTInit_C_32fc(rows, IPP_FFT_NODIV_BY_ANY,
			ippAlgHintFast, pDFTSpec, pDFTInitBuf);
		if (pDFTInitBuf) ippFree(pDFTInitBuf);

		tbb::parallel_for(tbb::blocked_range<int>(0, cols), [&](const tbb::blocked_range<int>& r) 
			{
			for (int col = r.begin(); col < r.end(); ++col) {

				int dis = col * rows;
				Ipp32fc* src = ippsMalloc_32fc(rows);
				Ipp32fc* dst = ippsMalloc_32fc(rows);

				Ipp8u* pDFTWorkBuf;
				pDFTWorkBuf = ippsMalloc_8u(sizeDFTWorkBuf);
				for (int row = 0; row < rows; ++row) {
					src[row].re = fft_data[dis + row];
					src[row].im = 0.0f;
				}
				ippsDFTFwd_CToC_32fc(src, dst, pDFTSpec, pDFTWorkBuf);  // DFT Forward Transformation

				for (int i = 0; i < rows; ++i) {
					dst[i].re /= base_cols_value[i];
					dst[i].im /= base_cols_value[i];
				}

				ippsDFTInv_CToC_32fc(dst, src, pDFTSpec, pDFTWorkBuf);  // Inverse DFT

				for (int row = 0; row < rows; ++row) {
					fft_data[dis + row] = src[row].re;
				}

				ippsFree(src);
				ippsFree(dst);
				if (pDFTWorkBuf) ippFree(pDFTWorkBuf);
			}
			});
		if (pDFTSpec) ippFree(pDFTSpec);
	}

	/*void Image2D::get_fft(Eigen::MatrixXf* value_mat, Eigen::MatrixXf* value_mat_fft)
	{
		int data_size_rows = eg_mat.rows();
		int data_size_cols = eg_mat.cols();
		int data_size_rows_2 = eg_mat.rows() / 2 + 1;
		int data_size_cols_2 = eg_mat.cols() / 2 + 1;
		float* fft_data = new float[data_size_rows * data_size_cols];
		fftwf_init_threads();
		int cpu_thread_number = omp_get_num_procs();
		fftwf_plan_with_nthreads(cpu_thread_number);
		memcpy(fft_data, eg_mat.data(), sizeof(float) * eg_mat.size());
		fftwf_complex* fft_out = (fftwf_complex*)fftw_malloc(sizeof(fftwf_complex) * data_size_rows * data_size_cols_2);
		if (planner_cols == nullptr)
		{
			planner_cols = fftwf_plan_many_dft_r2c(1, &data_size_cols, data_size_rows, fft_data, NULL,
				data_size_rows, 1, fft_out, NULL, data_size_rows, 1, FFTW_ESTIMATE);
		}
		fftwf_execute_dft_r2c(planner_cols, fft_data, fft_out);

		if (base_cols_value == nullptr)
		{
			float* fft_data_base_cols = fftwf_alloc_real(data_size_cols);
			for (unsigned int i = 0; i < data_size_cols; i++)
			{
				fft_data_base_cols[i] = 0;
			}
			fft_data_base_cols[0] = (11.0 / 20.0);
			fft_data_base_cols[1] = (13.0 / 60.0);
			fft_data_base_cols[2] = (1.0 / 120.0);
			fft_data_base_cols[data_size_cols - 2] = 1.0 / 120.0;
			fft_data_base_cols[data_size_cols - 1] = 13.0 / 60.0;
			fftwf_complex* fft_out_base_cols = fftwf_alloc_complex(data_size_cols_2);
			if (plan_base_cols == nullptr)
			{
				plan_base_cols = fftwf_plan_dft_r2c_1d(data_size_cols, fft_data_base_cols,
					fft_out_base_cols, FFTW_ESTIMATE);
			}

			fftwf_execute_dft_r2c(plan_base_cols, fft_data_base_cols, fft_out_base_cols);
			fftwf_free(fft_data_base_cols);
			base_cols_value = new float[data_size_cols];
			base_cols_value_length = data_size_cols;
			for (unsigned int j = 0; j < data_size_cols; ++j)
			{
				if (j >= data_size_cols_2)
				{
					base_cols_value[j] = base_cols_value[data_size_cols - j];
				}
				else
				{
					base_cols_value[j] = sqrt(fft_out_base_cols[j][0] * fft_out_base_cols[j][0] + fft_out_base_cols[j][1] * fft_out_base_cols[j][1]) * (float)data_size_cols;
				}
			}
			fftwf_free(fft_out_base_cols);
		}

		for (unsigned int i = 0; i < data_size_rows; ++i)
		{
			for (unsigned int j = 0; j < data_size_cols_2; ++j)
			{
				fft_out[i + j * data_size_rows][0] =
					fft_out[i + j * data_size_rows][0] / base_cols_value[j];
				fft_out[i + j * data_size_rows][1] =
					fft_out[i + j * data_size_rows][1] / base_cols_value[j];
			}
		}			
		if (planner_cols_inv == nullptr)
		{
			planner_cols_inv = fftwf_plan_many_dft_c2r(1, &data_size_cols, data_size_rows, fft_out, NULL,
				data_size_rows, 1, fft_data, NULL, data_size_rows, 1, FFTW_ESTIMATE);
		}
		fftwf_execute_dft_c2r(planner_cols_inv, fft_out, fft_data);

		fftwf_free(fft_out);
		fft_out = (fftwf_complex*)fftw_malloc(sizeof(fftwf_complex) * data_size_rows_2 * data_size_cols);
		if (planner_rows == nullptr)
		{
			planner_rows = fftwf_plan_many_dft_r2c(1, &data_size_rows, data_size_cols, fft_data, NULL,
				1, data_size_rows, fft_out, NULL, 1, data_size_rows_2, FFTW_ESTIMATE);
		}
		fftwf_execute_dft_r2c(planner_rows, fft_data, fft_out);

		if (base_rows_value == nullptr)
		{
			float* fft_data_base_rows = fftwf_alloc_real(data_size_rows);
			for (unsigned int i = 0; i < data_size_rows; i++)
			{
				fft_data_base_rows[i] = 0;
			}
			fft_data_base_rows[0] = (11.0 / 20.0);
			fft_data_base_rows[1] = (13.0 / 60.0);
			fft_data_base_rows[2] = (1.0 / 120.0);
			fft_data_base_rows[data_size_rows - 2] = 1.0 / 120.0;
			fft_data_base_rows[data_size_rows - 1] = 13.0 / 60.0;
			fftwf_complex* fft_out_base_rows = fftwf_alloc_complex(data_size_rows_2);
			if (plan_base_rows == nullptr)
			{
				plan_base_rows = fftwf_plan_dft_r2c_1d(data_size_rows, fft_data_base_rows,
					fft_out_base_rows, FFTW_ESTIMATE);
			}

			fftwf_execute_dft_r2c(plan_base_rows, fft_data_base_rows, fft_out_base_rows);
			fftwf_free(fft_data_base_rows);
			base_rows_value = new float[data_size_rows];
			base_rows_value_length = data_size_rows;
			for (unsigned int j = 0; j < data_size_rows; ++j)
			{
				if (j >= data_size_rows_2)
				{
					base_rows_value[j] = base_rows_value[data_size_rows - j];
				}
				else
				{
					base_rows_value[j] = sqrt(fft_out_base_rows[j][0] * fft_out_base_rows[j][0] + fft_out_base_rows[j][1] * fft_out_base_rows[j][1]) * data_size_rows;
				}
			}
			fftwf_free(fft_out_base_rows);
		}

		for (unsigned int i = 0; i < data_size_cols; ++i)
		{
			for (unsigned int j = 0; j < data_size_rows_2; ++j)
			{
				fft_out[i * data_size_rows_2 + j][0] =
					fft_out[i * data_size_rows_2 + j][0] / base_rows_value[j];
				fft_out[i * data_size_rows_2 + j][1] =
					fft_out[i * data_size_rows_2 + j][1] / base_rows_value[j];
			}
		}
		if (planner_rows_inv == nullptr)
		{
			planner_rows_inv = fftwf_plan_many_dft_c2r(1, &data_size_rows, data_size_cols, fft_out, NULL, 1,
				data_size_rows_2, fft_data, NULL, 1, data_size_rows, FFTW_ESTIMATE);
		}
		fftwf_execute_dft_c2r(planner_rows_inv, fft_out, fft_data);
		fftwf_free(fft_out);
		fftwf_cleanup_threads();

		memcpy(value_mat_fft->data(), fft_data, sizeof(float)* value_mat_fft->size());
		delete[] fft_data;
	}*/
	void Image2D::get_fft_ipp(Eigen::MatrixXf* value_mat, Eigen::MatrixXf* value_mat_fft)
	{
		int data_size_rows = eg_mat.rows();
		int data_size_cols = eg_mat.cols();
		int data_size_rows_2 = eg_mat.rows() / 2 + 1;
		int data_size_cols_2 = eg_mat.cols() / 2 + 1;
		float* fft_data = new float[data_size_rows * data_size_cols];
		memcpy(fft_data, eg_mat.data(), sizeof(float) * eg_mat.size());
		if (base_rows_value == nullptr)
		{
			float* fft_data_base_rows = fftwf_alloc_real(data_size_rows);
			for (unsigned int i = 0; i < data_size_rows; i++)
			{
				fft_data_base_rows[i] = 0;
			}
			fft_data_base_rows[0] = (11.0 / 20.0);
			fft_data_base_rows[1] = (13.0 / 60.0);
			fft_data_base_rows[2] = (1.0 / 120.0);
			fft_data_base_rows[data_size_rows - 2] = 1.0 / 120.0;
			fft_data_base_rows[data_size_rows - 1] = 13.0 / 60.0;
			fftwf_complex* fft_out_base_rows = fftwf_alloc_complex(data_size_rows_2);
			fftwf_plan plan_base_rows = fftwf_plan_dft_r2c_1d(data_size_rows, fft_data_base_rows,
				fft_out_base_rows, FFTW_ESTIMATE);
			fftwf_execute_dft_r2c(plan_base_rows, fft_data_base_rows, fft_out_base_rows);
			base_rows_value = new float[data_size_rows];
			base_rows_value_length = data_size_rows;
			for (unsigned int j = 0; j < data_size_rows; ++j)
			{
				if (j >= data_size_rows_2)
				{
					base_rows_value[j] = base_rows_value[data_size_rows - j];
				}
				else
				{
					base_rows_value[j] = sqrt(fft_out_base_rows[j][0] * fft_out_base_rows[j][0] + fft_out_base_rows[j][1] * fft_out_base_rows[j][1]) * data_size_rows;
				}
			}
			fftwf_destroy_plan(plan_base_rows);
			fftwf_free(fft_out_base_rows);
			fftwf_free(fft_data_base_rows);

		}
		
		if (base_cols_value == nullptr)
		{
			float* fft_data_base_cols = fftwf_alloc_real(data_size_cols);
			for (unsigned int i = 0; i < data_size_cols; i++)
			{
				fft_data_base_cols[i] = 0;
			}
			fft_data_base_cols[0] = (11.0 / 20.0);
			fft_data_base_cols[1] = (13.0 / 60.0);
			fft_data_base_cols[2] = (1.0 / 120.0);
			fft_data_base_cols[data_size_cols - 2] = 1.0 / 120.0;
			fft_data_base_cols[data_size_cols - 1] = 13.0 / 60.0;
			fftwf_complex* fft_out_base_cols = fftwf_alloc_complex(data_size_cols_2);
			fftwf_plan plan_base_cols = fftwf_plan_dft_r2c_1d(data_size_cols, fft_data_base_cols,
					fft_out_base_cols, FFTW_ESTIMATE);
			fftwf_execute_dft_r2c(plan_base_cols, fft_data_base_cols, fft_out_base_cols);
			base_cols_value = new float[data_size_cols];
			base_cols_value_length = data_size_cols;
			for (unsigned int j = 0; j < data_size_cols; ++j)
			{
				if (j >= data_size_cols_2)
				{
					base_cols_value[j] = base_cols_value[data_size_cols - j];
				}
				else
				{
					base_cols_value[j] = sqrt(fft_out_base_cols[j][0] * fft_out_base_cols[j][0] + fft_out_base_cols[j][1] * fft_out_base_cols[j][1]) * (float)data_size_cols;
				}
			}
			fftwf_destroy_plan(plan_base_cols);
			fftwf_free(fft_out_base_cols);
			fftwf_free(fft_data_base_cols);
		}
		process_fft_on_cols_tbb(fft_data, base_rows_value, data_size_rows, data_size_cols);
		process_fft_on_rows_tbb(fft_data, base_cols_value, data_size_rows, data_size_cols);
		memcpy(value_mat_fft->data(), fft_data , sizeof(float) * value_mat_fft->size());
		delete[] fft_data;
	}
	void Image2D::copy_fftwplan(Image2D* other)
	{
		if (other->base_cols_value_length > 0 && other->base_cols_value != nullptr)
		{
			if (base_cols_value)
			{
				delete[] base_cols_value;
				base_cols_value = nullptr;
			}
			base_cols_value = new float[other->base_cols_value_length];
			base_cols_value_length = other->base_cols_value_length;
			memcpy(base_cols_value, other->base_cols_value, base_cols_value_length * sizeof(float));
		}
		if (other->base_rows_value_length > 0 && other->base_rows_value != nullptr)
		{
			if (base_rows_value)
			{
				delete[] base_rows_value;
				base_rows_value = nullptr;
			}
			base_rows_value = new float[other->base_rows_value_length];
			base_rows_value_length = other->base_rows_value_length;
			memcpy(base_rows_value, other->base_rows_value, base_rows_value_length * sizeof(float));
		}
	}
	void Image2D::get_bicvar()
	{
		switch (DIC_P.interpolation_base)
		{
		case Neareast_Interpolation:
		{
			tbb::parallel_for(
				tbb::blocked_range2d<int>(1, eg_mat.rows() - 1, 1, eg_mat.cols() - 1),
				[&](const tbb::blocked_range2d<int>& r) {
					for (int pp = r.rows().begin(); pp != r.rows().end(); ++pp) {
						for (int qq = r.cols().begin(); qq != r.cols().end(); ++qq) {
							if (need_stop)
							{
								return;
							}
							interpcoef_mat.valid_mat[pp][qq] = true;
							interpcoef_mat.eg_mat[pp][qq].valid = true;
							interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 0) = 1.0 * eg_mat(pp + 1, qq) - 1.0 * eg_mat(pp, qq);
							interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 1) = 1.0 * eg_mat(pp, qq + 1) - 1.0 * eg_mat(pp, qq);
						}
					}
				});
		}
		break;
		case Liner_Interpolation:
		{
			tbb::parallel_for(
				tbb::blocked_range2d<int>(0, eg_mat.rows() - 1, 0, eg_mat.cols() - 1),
				[&](const tbb::blocked_range2d<int>& r) {
					for (int pp = r.rows().begin(); pp != r.rows().end(); ++pp) {
						for (int qq = r.cols().begin(); qq != r.cols().end(); ++qq) {
							if (need_stop)
							{
								return;
							}
							interpcoef_mat.valid_mat[pp][qq] = true;
							interpcoef_mat.eg_mat[pp][qq].valid = true;
							interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 0) = 1.0 * eg_mat(pp, qq);
							interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 0) = 1.0 * eg_mat(pp + 1, qq) - 1.0 * eg_mat(pp, qq);
							interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 1) = 1.0 * eg_mat(pp, qq + 1) - 1.0 * eg_mat(pp, qq);
							interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 1) = 1.0 * eg_mat(pp, qq) + 1.0 * eg_mat(pp + 1, qq + 1) - 1.0 * eg_mat(pp + 1, qq) - 1.0 * eg_mat(pp, qq + 1);
						}
					}
				});
		}
		break;
		case Cubic_Interpolation:
		{
			tbb::parallel_for(
				tbb::blocked_range2d<int>(0, eg_mat.rows() - 3, 0, eg_mat.cols() - 3),
				[&](const tbb::blocked_range2d<int>& r) {
					for (int pp = r.rows().begin(); pp != r.rows().end(); ++pp) {
						for (int qq = r.cols().begin(); qq != r.cols().end(); ++qq) {
							if (need_stop)
							{
								return;
							}
							interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 0) = eg_mat(pp, qq);
							interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 0) = (45 * eg_mat(pp + 1, qq)) / 56 - (3 * eg_mat(pp, qq)) / 56 - (33 * eg_mat(pp - 1, qq)) / 56 - (9 * eg_mat(pp + 2, qq)) / 56;
							interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(2, 0) = (57 * eg_mat(pp - 1, qq)) / 56 - (117 * eg_mat(pp, qq)) / 56 + (75 * eg_mat(pp + 1, qq)) / 56 - (15 * eg_mat(pp + 2, qq)) / 56;
							interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(3, 0) = (8 * eg_mat(pp, qq)) / 7 - (3 * eg_mat(pp - 1, qq)) / 7 - (8 * eg_mat(pp + 1, qq)) / 7 + (3 * eg_mat(pp + 2, qq)) / 7;
							interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 1) = (45 * eg_mat(pp, qq + 1)) / 56 - (3 * eg_mat(pp, qq)) / 56 - (33 * eg_mat(pp, qq - 1)) / 56 - (9 * eg_mat(pp, qq + 2)) / 56;
							interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 1) = (1089 * eg_mat(pp - 1, qq - 1)) / 3136 + (99 * eg_mat(pp - 1, qq)) / 3136 - (1485 * eg_mat(pp - 1, qq + 1)) / 3136 + (297 * eg_mat(pp - 1, qq + 2)) / 3136 + (99 * eg_mat(pp, qq - 1)) / 3136 + (9 * eg_mat(pp, qq)) / 3136 - (135 * eg_mat(pp, qq + 1)) / 3136 + (27 * eg_mat(pp, qq + 2)) / 3136 - (1485 * eg_mat(pp + 1, qq - 1)) / 3136 - (135 * eg_mat(pp + 1, qq)) / 3136 + (2025 * eg_mat(pp + 1, qq + 1)) / 3136 - (405 * eg_mat(pp + 1, qq + 2)) / 3136 + (297 * eg_mat(pp + 2, qq - 1)) / 3136 + (27 * eg_mat(pp + 2, qq)) / 3136 - (405 * eg_mat(pp + 2, qq + 1)) / 3136 + (81 * eg_mat(pp + 2, qq + 2)) / 3136;
							interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(2, 1) = (2565 * eg_mat(pp - 1, qq + 1)) / 3136 - (171 * eg_mat(pp - 1, qq)) / 3136 - (1881 * eg_mat(pp - 1, qq - 1)) / 3136 - (513 * eg_mat(pp - 1, qq + 2)) / 3136 + (3861 * eg_mat(pp, qq - 1)) / 3136 + (351 * eg_mat(pp, qq)) / 3136 - (5265 * eg_mat(pp, qq + 1)) / 3136 + (1053 * eg_mat(pp, qq + 2)) / 3136 - (2475 * eg_mat(pp + 1, qq - 1)) / 3136 - (225 * eg_mat(pp + 1, qq)) / 3136 + (3375 * eg_mat(pp + 1, qq + 1)) / 3136 - (675 * eg_mat(pp + 1, qq + 2)) / 3136 + (495 * eg_mat(pp + 2, qq - 1)) / 3136 + (45 * eg_mat(pp + 2, qq)) / 3136 - (675 * eg_mat(pp + 2, qq + 1)) / 3136 + (135 * eg_mat(pp + 2, qq + 2)) / 3136;
							interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(3, 1) = (99 * eg_mat(pp - 1, qq - 1)) / 392 + (9 * eg_mat(pp - 1, qq)) / 392 - (135 * eg_mat(pp - 1, qq + 1)) / 392 + (27 * eg_mat(pp - 1, qq + 2)) / 392 - (33 * eg_mat(pp, qq - 1)) / 49 - (3 * eg_mat(pp, qq)) / 49 + (45 * eg_mat(pp, qq + 1)) / 49 - (9 * eg_mat(pp, qq + 2)) / 49 + (33 * eg_mat(pp + 1, qq - 1)) / 49 + (3 * eg_mat(pp + 1, qq)) / 49 - (45 * eg_mat(pp + 1, qq + 1)) / 49 + (9 * eg_mat(pp + 1, qq + 2)) / 49 - (99 * eg_mat(pp + 2, qq - 1)) / 392 - (9 * eg_mat(pp + 2, qq)) / 392 + (135 * eg_mat(pp + 2, qq + 1)) / 392 - (27 * eg_mat(pp + 2, qq + 2)) / 392;
							interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 2) = (57 * eg_mat(pp, qq - 1)) / 56 - (117 * eg_mat(pp, qq)) / 56 + (75 * eg_mat(pp, qq + 1)) / 56 - (15 * eg_mat(pp, qq + 2)) / 56;
							interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 2) = (3861 * eg_mat(pp - 1, qq)) / 3136 - (1881 * eg_mat(pp - 1, qq - 1)) / 3136 - (2475 * eg_mat(pp - 1, qq + 1)) / 3136 + (495 * eg_mat(pp - 1, qq + 2)) / 3136 - (171 * eg_mat(pp, qq - 1)) / 3136 + (351 * eg_mat(pp, qq)) / 3136 - (225 * eg_mat(pp, qq + 1)) / 3136 + (45 * eg_mat(pp, qq + 2)) / 3136 + (2565 * eg_mat(pp + 1, qq - 1)) / 3136 - (5265 * eg_mat(pp + 1, qq)) / 3136 + (3375 * eg_mat(pp + 1, qq + 1)) / 3136 - (675 * eg_mat(pp + 1, qq + 2)) / 3136 - (513 * eg_mat(pp + 2, qq - 1)) / 3136 + (1053 * eg_mat(pp + 2, qq)) / 3136 - (675 * eg_mat(pp + 2, qq + 1)) / 3136 + (135 * eg_mat(pp + 2, qq + 2)) / 3136;
							interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(2, 2) = (3249 * eg_mat(pp - 1, qq - 1)) / 3136 - (6669 * eg_mat(pp - 1, qq)) / 3136 + (4275 * eg_mat(pp - 1, qq + 1)) / 3136 - (855 * eg_mat(pp - 1, qq + 2)) / 3136 - (6669 * eg_mat(pp, qq - 1)) / 3136 + (13689 * eg_mat(pp, qq)) / 3136 - (8775 * eg_mat(pp, qq + 1)) / 3136 + (1755 * eg_mat(pp, qq + 2)) / 3136 + (4275 * eg_mat(pp + 1, qq - 1)) / 3136 - (8775 * eg_mat(pp + 1, qq)) / 3136 + (5625 * eg_mat(pp + 1, qq + 1)) / 3136 - (1125 * eg_mat(pp + 1, qq + 2)) / 3136 - (855 * eg_mat(pp + 2, qq - 1)) / 3136 + (1755 * eg_mat(pp + 2, qq)) / 3136 - (1125 * eg_mat(pp + 2, qq + 1)) / 3136 + (225 * eg_mat(pp + 2, qq + 2)) / 3136;
							interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(3, 2) = (351 * eg_mat(pp - 1, qq)) / 392 - (171 * eg_mat(pp - 1, qq - 1)) / 392 - (225 * eg_mat(pp - 1, qq + 1)) / 392 + (45 * eg_mat(pp - 1, qq + 2)) / 392 + (57 * eg_mat(pp, qq - 1)) / 49 - (117 * eg_mat(pp, qq)) / 49 + (75 * eg_mat(pp, qq + 1)) / 49 - (15 * eg_mat(pp, qq + 2)) / 49 - (57 * eg_mat(pp + 1, qq - 1)) / 49 + (117 * eg_mat(pp + 1, qq)) / 49 - (75 * eg_mat(pp + 1, qq + 1)) / 49 + (15 * eg_mat(pp + 1, qq + 2)) / 49 + (171 * eg_mat(pp + 2, qq - 1)) / 392 - (351 * eg_mat(pp + 2, qq)) / 392 + (225 * eg_mat(pp + 2, qq + 1)) / 392 - (45 * eg_mat(pp + 2, qq + 2)) / 392;
							interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 3) = (8 * eg_mat(pp, qq)) / 7 - (3 * eg_mat(pp, qq - 1)) / 7 - (8 * eg_mat(pp, qq + 1)) / 7 + (3 * eg_mat(pp, qq + 2)) / 7;
							interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 3) = (99 * eg_mat(pp - 1, qq - 1)) / 392 - (33 * eg_mat(pp - 1, qq)) / 49 + (33 * eg_mat(pp - 1, qq + 1)) / 49 - (99 * eg_mat(pp - 1, qq + 2)) / 392 + (9 * eg_mat(pp, qq - 1)) / 392 - (3 * eg_mat(pp, qq)) / 49 + (3 * eg_mat(pp, qq + 1)) / 49 - (9 * eg_mat(pp, qq + 2)) / 392 - (135 * eg_mat(pp + 1, qq - 1)) / 392 + (45 * eg_mat(pp + 1, qq)) / 49 - (45 * eg_mat(pp + 1, qq + 1)) / 49 + (135 * eg_mat(pp + 1, qq + 2)) / 392 + (27 * eg_mat(pp + 2, qq - 1)) / 392 - (9 * eg_mat(pp + 2, qq)) / 49 + (9 * eg_mat(pp + 2, qq + 1)) / 49 - (27 * eg_mat(pp + 2, qq + 2)) / 392;
							interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(2, 3) = (57 * eg_mat(pp - 1, qq)) / 49 - (171 * eg_mat(pp - 1, qq - 1)) / 392 - (57 * eg_mat(pp - 1, qq + 1)) / 49 + (171 * eg_mat(pp - 1, qq + 2)) / 392 + (351 * eg_mat(pp, qq - 1)) / 392 - (117 * eg_mat(pp, qq)) / 49 + (117 * eg_mat(pp, qq + 1)) / 49 - (351 * eg_mat(pp, qq + 2)) / 392 - (225 * eg_mat(pp + 1, qq - 1)) / 392 + (75 * eg_mat(pp + 1, qq)) / 49 - (75 * eg_mat(pp + 1, qq + 1)) / 49 + (225 * eg_mat(pp + 1, qq + 2)) / 392 + (45 * eg_mat(pp + 2, qq - 1)) / 392 - (15 * eg_mat(pp + 2, qq)) / 49 + (15 * eg_mat(pp + 2, qq + 1)) / 49 - (45 * eg_mat(pp + 2, qq + 2)) / 392;
							interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(3, 3) = (9 * eg_mat(pp - 1, qq - 1)) / 49 - (24 * eg_mat(pp - 1, qq)) / 49 + (24 * eg_mat(pp - 1, qq + 1)) / 49 - (9 * eg_mat(pp - 1, qq + 2)) / 49 - (24 * eg_mat(pp, qq - 1)) / 49 + (64 * eg_mat(pp, qq)) / 49 - (64 * eg_mat(pp, qq + 1)) / 49 + (24 * eg_mat(pp, qq + 2)) / 49 + (24 * eg_mat(pp + 1, qq - 1)) / 49 - (64 * eg_mat(pp + 1, qq)) / 49 + (64 * eg_mat(pp + 1, qq + 1)) / 49 - (24 * eg_mat(pp + 1, qq + 2)) / 49 - (9 * eg_mat(pp + 2, qq - 1)) / 49 + (24 * eg_mat(pp + 2, qq)) / 49 - (24 * eg_mat(pp + 2, qq + 1)) / 49 + (9 * eg_mat(pp + 2, qq + 2)) / 49;
							interpcoef_mat.eg_mat[pp][qq].valid = true;
							interpcoef_mat.valid_mat[pp][qq] = true;
						}
					}
				});

		}
			break;
		default:
		{
			get_fft_ipp(&eg_mat, &eg_mat_fft);
			tbb::parallel_for(int(2), int(eg_mat.rows() - 3), [&](int pp) {
				for (int qq = 2; qq < (eg_mat.cols() - 3); ++qq) {
					if (need_stop)
					{
						return;
					}
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 0) = 0.00006944444444444444 * eg_mat_fft(pp - 2, qq - 2) + 0.001805555555555556 * eg_mat_fft(pp - 1, qq - 2) + 0.001805555555555556 * eg_mat_fft(pp + 2, qq - 1) + 0.004583333333333333 * eg_mat_fft(pp - 2, qq) + 0.1191666666666667 * eg_mat_fft(pp - 1, qq) + 0.3025 * eg_mat_fft(pp, qq) + 0.1191666666666667 * eg_mat_fft(pp + 1, qq) + 0.004583333333333333 * eg_mat_fft(pp + 2, qq) + 0.001805555555555556 * eg_mat_fft(pp - 2, qq + 1) + 0.04694444444444444 * eg_mat_fft(pp - 1, qq + 1) + 0.004583333333333333 * eg_mat_fft(pp, qq - 2) + 0.1191666666666667 * eg_mat_fft(pp, qq + 1) + 0.04694444444444444 * eg_mat_fft(pp + 1, qq + 1) + 0.001805555555555556 * eg_mat_fft(pp + 2, qq + 1) + 0.00006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.001805555555555556 * eg_mat_fft(pp - 1, qq + 2) + 0.004583333333333333 * eg_mat_fft(pp, qq + 2) + 0.001805555555555556 * eg_mat_fft(pp + 1, qq + 2) + 0.00006944444444444444 * eg_mat_fft(pp + 2, qq + 2) + 0.001805555555555556 * eg_mat_fft(pp + 1, qq - 2) + 0.00006944444444444444 * eg_mat_fft(pp + 2, qq - 2) + 0.001805555555555556 * eg_mat_fft(pp - 2, qq - 1) + 0.04694444444444444 * eg_mat_fft(pp - 1, qq - 1) + 0.1191666666666667 * eg_mat_fft(pp, qq - 1) + 0.04694444444444444 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 0) = 0.009027777777777778 * eg_mat_fft(pp + 2, qq - 1) - 0.003472222222222222 * eg_mat_fft(pp - 1, qq - 2) - 0.0003472222222222222 * eg_mat_fft(pp - 2, qq - 2) - 0.02291666666666667 * eg_mat_fft(pp - 2, qq) - 0.2291666666666667 * eg_mat_fft(pp - 1, qq) + 0.2291666666666667 * eg_mat_fft(pp + 1, qq) + 0.02291666666666667 * eg_mat_fft(pp + 2, qq) - 0.009027777777777778 * eg_mat_fft(pp - 2, qq + 1) - 0.09027777777777778 * eg_mat_fft(pp - 1, qq + 1) + 0.09027777777777778 * eg_mat_fft(pp + 1, qq + 1) + 0.009027777777777778 * eg_mat_fft(pp + 2, qq + 1) - 0.0003472222222222222 * eg_mat_fft(pp - 2, qq + 2) - 0.003472222222222222 * eg_mat_fft(pp - 1, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 1, qq + 2) + 0.0003472222222222222 * eg_mat_fft(pp + 2, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 1, qq - 2) + 0.0003472222222222222 * eg_mat_fft(pp + 2, qq - 2) - 0.009027777777777778 * eg_mat_fft(pp - 2, qq - 1) - 0.09027777777777778 * eg_mat_fft(pp - 1, qq - 1) + 0.09027777777777778 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(2, 0) = 0.0006944444444444444 * eg_mat_fft(pp - 2, qq - 2) + 0.001388888888888889 * eg_mat_fft(pp - 1, qq - 2) + 0.01805555555555556 * eg_mat_fft(pp + 2, qq - 1) + 0.04583333333333333 * eg_mat_fft(pp - 2, qq) + 0.09166666666666667 * eg_mat_fft(pp - 1, qq) - 0.275 * eg_mat_fft(pp, qq) + 0.09166666666666667 * eg_mat_fft(pp + 1, qq) + 0.04583333333333333 * eg_mat_fft(pp + 2, qq) + 0.01805555555555556 * eg_mat_fft(pp - 2, qq + 1) + 0.03611111111111111 * eg_mat_fft(pp - 1, qq + 1) - 0.004166666666666667 * eg_mat_fft(pp, qq - 2) - 0.1083333333333333 * eg_mat_fft(pp, qq + 1) + 0.03611111111111111 * eg_mat_fft(pp + 1, qq + 1) + 0.01805555555555556 * eg_mat_fft(pp + 2, qq + 1) + 0.0006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.001388888888888889 * eg_mat_fft(pp - 1, qq + 2) - 0.004166666666666667 * eg_mat_fft(pp, qq + 2) + 0.001388888888888889 * eg_mat_fft(pp + 1, qq + 2) + 0.0006944444444444444 * eg_mat_fft(pp + 2, qq + 2) + 0.001388888888888889 * eg_mat_fft(pp + 1, qq - 2) + 0.0006944444444444444 * eg_mat_fft(pp + 2, qq - 2) + 0.01805555555555556 * eg_mat_fft(pp - 2, qq - 1) + 0.03611111111111111 * eg_mat_fft(pp - 1, qq - 1) - 0.1083333333333333 * eg_mat_fft(pp, qq - 1) + 0.03611111111111111 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(3, 0) = 0.001388888888888889 * eg_mat_fft(pp - 1, qq - 2) - 0.0006944444444444444 * eg_mat_fft(pp - 2, qq - 2) + 0.01805555555555556 * eg_mat_fft(pp + 2, qq - 1) - 0.04583333333333333 * eg_mat_fft(pp - 2, qq) + 0.09166666666666667 * eg_mat_fft(pp - 1, qq) - 0.09166666666666667 * eg_mat_fft(pp + 1, qq) + 0.04583333333333333 * eg_mat_fft(pp + 2, qq) - 0.01805555555555556 * eg_mat_fft(pp - 2, qq + 1) + 0.03611111111111111 * eg_mat_fft(pp - 1, qq + 1) - 0.03611111111111111 * eg_mat_fft(pp + 1, qq + 1) + 0.01805555555555556 * eg_mat_fft(pp + 2, qq + 1) - 0.0006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.001388888888888889 * eg_mat_fft(pp - 1, qq + 2) - 0.001388888888888889 * eg_mat_fft(pp + 1, qq + 2) + 0.0006944444444444444 * eg_mat_fft(pp + 2, qq + 2) - 0.001388888888888889 * eg_mat_fft(pp + 1, qq - 2) + 0.0006944444444444444 * eg_mat_fft(pp + 2, qq - 2) - 0.01805555555555556 * eg_mat_fft(pp - 2, qq - 1) + 0.03611111111111111 * eg_mat_fft(pp - 1, qq - 1) - 0.03611111111111111 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(4, 0) = 0.0003472222222222222 * eg_mat_fft(pp - 2, qq - 2) - 0.001388888888888889 * eg_mat_fft(pp - 1, qq - 2) + 0.009027777777777778 * eg_mat_fft(pp + 2, qq - 1) + 0.02291666666666667 * eg_mat_fft(pp - 2, qq) - 0.09166666666666667 * eg_mat_fft(pp - 1, qq) + 0.1375 * eg_mat_fft(pp, qq) - 0.09166666666666667 * eg_mat_fft(pp + 1, qq) + 0.02291666666666667 * eg_mat_fft(pp + 2, qq) + 0.009027777777777778 * eg_mat_fft(pp - 2, qq + 1) - 0.03611111111111111 * eg_mat_fft(pp - 1, qq + 1) + 0.002083333333333333 * eg_mat_fft(pp, qq - 2) + 0.05416666666666667 * eg_mat_fft(pp, qq + 1) - 0.03611111111111111 * eg_mat_fft(pp + 1, qq + 1) + 0.009027777777777778 * eg_mat_fft(pp + 2, qq + 1) + 0.0003472222222222222 * eg_mat_fft(pp - 2, qq + 2) - 0.001388888888888889 * eg_mat_fft(pp - 1, qq + 2) + 0.002083333333333333 * eg_mat_fft(pp, qq + 2) - 0.001388888888888889 * eg_mat_fft(pp + 1, qq + 2) + 0.0003472222222222222 * eg_mat_fft(pp + 2, qq + 2) - 0.001388888888888889 * eg_mat_fft(pp + 1, qq - 2) + 0.0003472222222222222 * eg_mat_fft(pp + 2, qq - 2) + 0.009027777777777778 * eg_mat_fft(pp - 2, qq - 1) - 0.03611111111111111 * eg_mat_fft(pp - 1, qq - 1) + 0.05416666666666667 * eg_mat_fft(pp, qq - 1) - 0.03611111111111111 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(5, 0) = 0.0003472222222222222 * eg_mat_fft(pp - 1, qq - 2) - 0.00006944444444444444 * eg_mat_fft(pp - 2, qq - 2) - 0.009027777777777778 * eg_mat_fft(pp + 2, qq - 1) + 0.001805555555555556 * eg_mat_fft(pp + 3, qq - 1) - 0.004583333333333333 * eg_mat_fft(pp - 2, qq) + 0.02291666666666667 * eg_mat_fft(pp - 1, qq) - 0.04583333333333333 * eg_mat_fft(pp, qq) + 0.04583333333333333 * eg_mat_fft(pp + 1, qq) - 0.02291666666666667 * eg_mat_fft(pp + 2, qq) + 0.004583333333333333 * eg_mat_fft(pp + 3, qq) - 0.001805555555555556 * eg_mat_fft(pp - 2, qq + 1) + 0.009027777777777778 * eg_mat_fft(pp - 1, qq + 1) - 0.0006944444444444444 * eg_mat_fft(pp, qq - 2) - 0.01805555555555556 * eg_mat_fft(pp, qq + 1) + 0.01805555555555556 * eg_mat_fft(pp + 1, qq + 1) - 0.009027777777777778 * eg_mat_fft(pp + 2, qq + 1) + 0.001805555555555556 * eg_mat_fft(pp + 3, qq + 1) - 0.00006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.0003472222222222222 * eg_mat_fft(pp - 1, qq + 2) - 0.0006944444444444444 * eg_mat_fft(pp, qq + 2) + 0.0006944444444444444 * eg_mat_fft(pp + 1, qq + 2) - 0.0003472222222222222 * eg_mat_fft(pp + 2, qq + 2) + 0.00006944444444444444 * eg_mat_fft(pp + 3, qq + 2) + 0.0006944444444444444 * eg_mat_fft(pp + 1, qq - 2) - 0.0003472222222222222 * eg_mat_fft(pp + 2, qq - 2) + 0.00006944444444444444 * eg_mat_fft(pp + 3, qq - 2) - 0.001805555555555556 * eg_mat_fft(pp - 2, qq - 1) + 0.009027777777777778 * eg_mat_fft(pp - 1, qq - 1) - 0.01805555555555556 * eg_mat_fft(pp, qq - 1) + 0.01805555555555556 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 1) = 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 1) - 0.009027777777777778 * eg_mat_fft(pp - 1, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 1) - 0.0003472222222222222 * eg_mat_fft(pp - 2, qq - 2) + 0.09027777777777778 * eg_mat_fft(pp - 1, qq + 1) - 0.02291666666666667 * eg_mat_fft(pp, qq - 2) + 0.2291666666666667 * eg_mat_fft(pp, qq + 1) + 0.09027777777777778 * eg_mat_fft(pp + 1, qq + 1) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 1) + 0.0003472222222222222 * eg_mat_fft(pp - 2, qq + 2) + 0.009027777777777778 * eg_mat_fft(pp - 1, qq + 2) + 0.02291666666666667 * eg_mat_fft(pp, qq + 2) + 0.009027777777777778 * eg_mat_fft(pp + 1, qq + 2) + 0.0003472222222222222 * eg_mat_fft(pp + 2, qq + 2) - 0.009027777777777778 * eg_mat_fft(pp + 1, qq - 2) - 0.0003472222222222222 * eg_mat_fft(pp + 2, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 1) - 0.09027777777777778 * eg_mat_fft(pp - 1, qq - 1) - 0.2291666666666667 * eg_mat_fft(pp, qq - 1) - 0.09027777777777778 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 1) = 0.001736111111111111 * eg_mat_fft(pp - 2, qq - 2) + 0.01736111111111111 * eg_mat_fft(pp - 1, qq - 2) - 0.01736111111111111 * eg_mat_fft(pp + 2, qq - 1) - 0.01736111111111111 * eg_mat_fft(pp - 2, qq + 1) - 0.1736111111111111 * eg_mat_fft(pp - 1, qq + 1) + 0.1736111111111111 * eg_mat_fft(pp + 1, qq + 1) + 0.01736111111111111 * eg_mat_fft(pp + 2, qq + 1) - 0.001736111111111111 * eg_mat_fft(pp - 2, qq + 2) - 0.01736111111111111 * eg_mat_fft(pp - 1, qq + 2) + 0.01736111111111111 * eg_mat_fft(pp + 1, qq + 2) + 0.001736111111111111 * eg_mat_fft(pp + 2, qq + 2) - 0.01736111111111111 * eg_mat_fft(pp + 1, qq - 2) - 0.001736111111111111 * eg_mat_fft(pp + 2, qq - 2) + 0.01736111111111111 * eg_mat_fft(pp - 2, qq - 1) + 0.1736111111111111 * eg_mat_fft(pp - 1, qq - 1) - 0.1736111111111111 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(2, 1) = 0.03472222222222222 * eg_mat_fft(pp - 2, qq + 1) - 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 2) - 0.03472222222222222 * eg_mat_fft(pp + 2, qq - 1) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 2) + 0.06944444444444444 * eg_mat_fft(pp - 1, qq + 1) + 0.02083333333333333 * eg_mat_fft(pp, qq - 2) - 0.2083333333333333 * eg_mat_fft(pp, qq + 1) + 0.06944444444444444 * eg_mat_fft(pp + 1, qq + 1) + 0.03472222222222222 * eg_mat_fft(pp + 2, qq + 1) + 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 2) - 0.02083333333333333 * eg_mat_fft(pp, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 2) - 0.03472222222222222 * eg_mat_fft(pp - 2, qq - 1) - 0.06944444444444444 * eg_mat_fft(pp - 1, qq - 1) + 0.2083333333333333 * eg_mat_fft(pp, qq - 1) - 0.06944444444444444 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(3, 1) = 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 2) - 0.03472222222222222 * eg_mat_fft(pp + 2, qq - 1) - 0.03472222222222222 * eg_mat_fft(pp - 2, qq + 1) + 0.06944444444444444 * eg_mat_fft(pp - 1, qq + 1) - 0.06944444444444444 * eg_mat_fft(pp + 1, qq + 1) + 0.03472222222222222 * eg_mat_fft(pp + 2, qq + 1) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 2) + 0.03472222222222222 * eg_mat_fft(pp - 2, qq - 1) - 0.06944444444444444 * eg_mat_fft(pp - 1, qq - 1) + 0.06944444444444444 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(4, 1) = 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 2) - 0.001736111111111111 * eg_mat_fft(pp - 2, qq - 2) - 0.01736111111111111 * eg_mat_fft(pp + 2, qq - 1) + 0.01736111111111111 * eg_mat_fft(pp - 2, qq + 1) - 0.06944444444444444 * eg_mat_fft(pp - 1, qq + 1) - 0.01041666666666667 * eg_mat_fft(pp, qq - 2) + 0.1041666666666667 * eg_mat_fft(pp, qq + 1) - 0.06944444444444444 * eg_mat_fft(pp + 1, qq + 1) + 0.01736111111111111 * eg_mat_fft(pp + 2, qq + 1) + 0.001736111111111111 * eg_mat_fft(pp - 2, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 2) + 0.01041666666666667 * eg_mat_fft(pp, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 2) + 0.001736111111111111 * eg_mat_fft(pp + 2, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq - 2) - 0.001736111111111111 * eg_mat_fft(pp + 2, qq - 2) - 0.01736111111111111 * eg_mat_fft(pp - 2, qq - 1) + 0.06944444444444444 * eg_mat_fft(pp - 1, qq - 1) - 0.1041666666666667 * eg_mat_fft(pp, qq - 1) + 0.06944444444444444 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(5, 1) = 0.0003472222222222222 * eg_mat_fft(pp - 2, qq - 2) - 0.001736111111111111 * eg_mat_fft(pp - 1, qq - 2) + 0.01736111111111111 * eg_mat_fft(pp + 2, qq - 1) - 0.003472222222222222 * eg_mat_fft(pp + 3, qq - 1) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 1) + 0.01736111111111111 * eg_mat_fft(pp - 1, qq + 1) + 0.003472222222222222 * eg_mat_fft(pp, qq - 2) - 0.03472222222222222 * eg_mat_fft(pp, qq + 1) + 0.03472222222222222 * eg_mat_fft(pp + 1, qq + 1) - 0.01736111111111111 * eg_mat_fft(pp + 2, qq + 1) + 0.003472222222222222 * eg_mat_fft(pp + 3, qq + 1) - 0.0003472222222222222 * eg_mat_fft(pp - 2, qq + 2) + 0.001736111111111111 * eg_mat_fft(pp - 1, qq + 2) - 0.003472222222222222 * eg_mat_fft(pp, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 1, qq + 2) - 0.001736111111111111 * eg_mat_fft(pp + 2, qq + 2) + 0.0003472222222222222 * eg_mat_fft(pp + 3, qq + 2) - 0.003472222222222222 * eg_mat_fft(pp + 1, qq - 2) + 0.001736111111111111 * eg_mat_fft(pp + 2, qq - 2) - 0.0003472222222222222 * eg_mat_fft(pp + 3, qq - 2) + 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 1) - 0.01736111111111111 * eg_mat_fft(pp - 1, qq - 1) + 0.03472222222222222 * eg_mat_fft(pp, qq - 1) - 0.03472222222222222 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 2) = 0.0006944444444444444 * eg_mat_fft(pp - 2, qq - 2) + 0.01805555555555556 * eg_mat_fft(pp - 1, qq - 2) + 0.001388888888888889 * eg_mat_fft(pp + 2, qq - 1) - 0.004166666666666667 * eg_mat_fft(pp - 2, qq) - 0.1083333333333333 * eg_mat_fft(pp - 1, qq) - 0.275 * eg_mat_fft(pp, qq) - 0.1083333333333333 * eg_mat_fft(pp + 1, qq) - 0.004166666666666667 * eg_mat_fft(pp + 2, qq) + 0.001388888888888889 * eg_mat_fft(pp - 2, qq + 1) + 0.03611111111111111 * eg_mat_fft(pp - 1, qq + 1) + 0.04583333333333333 * eg_mat_fft(pp, qq - 2) + 0.09166666666666667 * eg_mat_fft(pp, qq + 1) + 0.03611111111111111 * eg_mat_fft(pp + 1, qq + 1) + 0.001388888888888889 * eg_mat_fft(pp + 2, qq + 1) + 0.0006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.01805555555555556 * eg_mat_fft(pp - 1, qq + 2) + 0.04583333333333333 * eg_mat_fft(pp, qq + 2) + 0.01805555555555556 * eg_mat_fft(pp + 1, qq + 2) + 0.0006944444444444444 * eg_mat_fft(pp + 2, qq + 2) + 0.01805555555555556 * eg_mat_fft(pp + 1, qq - 2) + 0.0006944444444444444 * eg_mat_fft(pp + 2, qq - 2) + 0.001388888888888889 * eg_mat_fft(pp - 2, qq - 1) + 0.03611111111111111 * eg_mat_fft(pp - 1, qq - 1) + 0.09166666666666667 * eg_mat_fft(pp, qq - 1) + 0.03611111111111111 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 2) = 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 1) - 0.03472222222222222 * eg_mat_fft(pp - 1, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 2) + 0.02083333333333333 * eg_mat_fft(pp - 2, qq) + 0.2083333333333333 * eg_mat_fft(pp - 1, qq) - 0.2083333333333333 * eg_mat_fft(pp + 1, qq) - 0.02083333333333333 * eg_mat_fft(pp + 2, qq) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 1) - 0.06944444444444444 * eg_mat_fft(pp - 1, qq + 1) + 0.06944444444444444 * eg_mat_fft(pp + 1, qq + 1) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 1) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 2) - 0.03472222222222222 * eg_mat_fft(pp - 1, qq + 2) + 0.03472222222222222 * eg_mat_fft(pp + 1, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) + 0.03472222222222222 * eg_mat_fft(pp + 1, qq - 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq - 1) - 0.06944444444444444 * eg_mat_fft(pp - 1, qq - 1) + 0.06944444444444444 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(2, 2) = 0.006944444444444444 * eg_mat_fft(pp - 2, qq - 2) + 0.01388888888888889 * eg_mat_fft(pp - 1, qq - 2) + 0.01388888888888889 * eg_mat_fft(pp + 2, qq - 1) - 0.04166666666666667 * eg_mat_fft(pp - 2, qq) - 0.08333333333333333 * eg_mat_fft(pp - 1, qq) + 0.25 * eg_mat_fft(pp, qq) - 0.08333333333333333 * eg_mat_fft(pp + 1, qq) - 0.04166666666666667 * eg_mat_fft(pp + 2, qq) + 0.01388888888888889 * eg_mat_fft(pp - 2, qq + 1) + 0.02777777777777778 * eg_mat_fft(pp - 1, qq + 1) - 0.04166666666666667 * eg_mat_fft(pp, qq - 2) - 0.08333333333333333 * eg_mat_fft(pp, qq + 1) + 0.02777777777777778 * eg_mat_fft(pp + 1, qq + 1) + 0.01388888888888889 * eg_mat_fft(pp + 2, qq + 1) + 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.01388888888888889 * eg_mat_fft(pp - 1, qq + 2) - 0.04166666666666667 * eg_mat_fft(pp, qq + 2) + 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 2) + 0.01388888888888889 * eg_mat_fft(pp + 1, qq - 2) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 2) + 0.01388888888888889 * eg_mat_fft(pp - 2, qq - 1) + 0.02777777777777778 * eg_mat_fft(pp - 1, qq - 1) - 0.08333333333333333 * eg_mat_fft(pp, qq - 1) + 0.02777777777777778 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(3, 2) = 0.01388888888888889 * eg_mat_fft(pp - 1, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq - 2) + 0.01388888888888889 * eg_mat_fft(pp + 2, qq - 1) + 0.04166666666666667 * eg_mat_fft(pp - 2, qq) - 0.08333333333333333 * eg_mat_fft(pp - 1, qq) + 0.08333333333333333 * eg_mat_fft(pp + 1, qq) - 0.04166666666666667 * eg_mat_fft(pp + 2, qq) - 0.01388888888888889 * eg_mat_fft(pp - 2, qq + 1) + 0.02777777777777778 * eg_mat_fft(pp - 1, qq + 1) - 0.02777777777777778 * eg_mat_fft(pp + 1, qq + 1) + 0.01388888888888889 * eg_mat_fft(pp + 2, qq + 1) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.01388888888888889 * eg_mat_fft(pp - 1, qq + 2) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 2) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq - 2) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 2) - 0.01388888888888889 * eg_mat_fft(pp - 2, qq - 1) + 0.02777777777777778 * eg_mat_fft(pp - 1, qq - 1) - 0.02777777777777778 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(4, 2) = 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 2) - 0.01388888888888889 * eg_mat_fft(pp - 1, qq - 2) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 1) - 0.02083333333333333 * eg_mat_fft(pp - 2, qq) + 0.08333333333333333 * eg_mat_fft(pp - 1, qq) - 0.125 * eg_mat_fft(pp, qq) + 0.08333333333333333 * eg_mat_fft(pp + 1, qq) - 0.02083333333333333 * eg_mat_fft(pp + 2, qq) + 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 1) - 0.02777777777777778 * eg_mat_fft(pp - 1, qq + 1) + 0.02083333333333333 * eg_mat_fft(pp, qq - 2) + 0.04166666666666667 * eg_mat_fft(pp, qq + 1) - 0.02777777777777778 * eg_mat_fft(pp + 1, qq + 1) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 1) + 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 2) - 0.01388888888888889 * eg_mat_fft(pp - 1, qq + 2) + 0.02083333333333333 * eg_mat_fft(pp, qq + 2) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq - 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 2) + 0.006944444444444444 * eg_mat_fft(pp - 2, qq - 1) - 0.02777777777777778 * eg_mat_fft(pp - 1, qq - 1) + 0.04166666666666667 * eg_mat_fft(pp, qq - 1) - 0.02777777777777778 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(5, 2) = 0.003472222222222222 * eg_mat_fft(pp - 1, qq - 2) - 0.0006944444444444444 * eg_mat_fft(pp - 2, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 1) + 0.001388888888888889 * eg_mat_fft(pp + 3, qq - 1) + 0.004166666666666667 * eg_mat_fft(pp - 2, qq) - 0.02083333333333333 * eg_mat_fft(pp - 1, qq) + 0.04166666666666667 * eg_mat_fft(pp, qq) - 0.04166666666666667 * eg_mat_fft(pp + 1, qq) + 0.02083333333333333 * eg_mat_fft(pp + 2, qq) - 0.004166666666666667 * eg_mat_fft(pp + 3, qq) - 0.001388888888888889 * eg_mat_fft(pp - 2, qq + 1) + 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 1) - 0.006944444444444444 * eg_mat_fft(pp, qq - 2) - 0.01388888888888889 * eg_mat_fft(pp, qq + 1) + 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 1) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 1) + 0.001388888888888889 * eg_mat_fft(pp + 3, qq + 1) - 0.0006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp - 1, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 2) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) + 0.0006944444444444444 * eg_mat_fft(pp + 3, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 2) + 0.0006944444444444444 * eg_mat_fft(pp + 3, qq - 2) - 0.001388888888888889 * eg_mat_fft(pp - 2, qq - 1) + 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 1) - 0.01388888888888889 * eg_mat_fft(pp, qq - 1) + 0.01388888888888889 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 3) = 0.001388888888888889 * eg_mat_fft(pp + 2, qq - 1) - 0.01805555555555556 * eg_mat_fft(pp - 1, qq - 2) - 0.0006944444444444444 * eg_mat_fft(pp - 2, qq - 2) - 0.001388888888888889 * eg_mat_fft(pp - 2, qq + 1) - 0.03611111111111111 * eg_mat_fft(pp - 1, qq + 1) - 0.04583333333333333 * eg_mat_fft(pp, qq - 2) - 0.09166666666666667 * eg_mat_fft(pp, qq + 1) - 0.03611111111111111 * eg_mat_fft(pp + 1, qq + 1) - 0.001388888888888889 * eg_mat_fft(pp + 2, qq + 1) + 0.0006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.01805555555555556 * eg_mat_fft(pp - 1, qq + 2) + 0.04583333333333333 * eg_mat_fft(pp, qq + 2) + 0.01805555555555556 * eg_mat_fft(pp + 1, qq + 2) + 0.0006944444444444444 * eg_mat_fft(pp + 2, qq + 2) - 0.01805555555555556 * eg_mat_fft(pp + 1, qq - 2) - 0.0006944444444444444 * eg_mat_fft(pp + 2, qq - 2) + 0.001388888888888889 * eg_mat_fft(pp - 2, qq - 1) + 0.03611111111111111 * eg_mat_fft(pp - 1, qq - 1) + 0.09166666666666667 * eg_mat_fft(pp, qq - 1) + 0.03611111111111111 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 3) = 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 2) + 0.03472222222222222 * eg_mat_fft(pp - 1, qq - 2) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 1) + 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 1) + 0.06944444444444444 * eg_mat_fft(pp - 1, qq + 1) - 0.06944444444444444 * eg_mat_fft(pp + 1, qq + 1) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 1) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 2) - 0.03472222222222222 * eg_mat_fft(pp - 1, qq + 2) + 0.03472222222222222 * eg_mat_fft(pp + 1, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) - 0.03472222222222222 * eg_mat_fft(pp + 1, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq - 1) - 0.06944444444444444 * eg_mat_fft(pp - 1, qq - 1) + 0.06944444444444444 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(2, 3) = 0.01388888888888889 * eg_mat_fft(pp + 2, qq - 1) - 0.01388888888888889 * eg_mat_fft(pp - 1, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq - 2) - 0.01388888888888889 * eg_mat_fft(pp - 2, qq + 1) - 0.02777777777777778 * eg_mat_fft(pp - 1, qq + 1) + 0.04166666666666667 * eg_mat_fft(pp, qq - 2) + 0.08333333333333333 * eg_mat_fft(pp, qq + 1) - 0.02777777777777778 * eg_mat_fft(pp + 1, qq + 1) - 0.01388888888888889 * eg_mat_fft(pp + 2, qq + 1) + 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.01388888888888889 * eg_mat_fft(pp - 1, qq + 2) - 0.04166666666666667 * eg_mat_fft(pp, qq + 2) + 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 2) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 2) + 0.01388888888888889 * eg_mat_fft(pp - 2, qq - 1) + 0.02777777777777778 * eg_mat_fft(pp - 1, qq - 1) - 0.08333333333333333 * eg_mat_fft(pp, qq - 1) + 0.02777777777777778 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(3, 3) = 0.006944444444444444 * eg_mat_fft(pp - 2, qq - 2) - 0.01388888888888889 * eg_mat_fft(pp - 1, qq - 2) + 0.01388888888888889 * eg_mat_fft(pp + 2, qq - 1) + 0.01388888888888889 * eg_mat_fft(pp - 2, qq + 1) - 0.02777777777777778 * eg_mat_fft(pp - 1, qq + 1) + 0.02777777777777778 * eg_mat_fft(pp + 1, qq + 1) - 0.01388888888888889 * eg_mat_fft(pp + 2, qq + 1) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.01388888888888889 * eg_mat_fft(pp - 1, qq + 2) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 2) + 0.01388888888888889 * eg_mat_fft(pp + 1, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 2) - 0.01388888888888889 * eg_mat_fft(pp - 2, qq - 1) + 0.02777777777777778 * eg_mat_fft(pp - 1, qq - 1) - 0.02777777777777778 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(4, 3) = 0.01388888888888889 * eg_mat_fft(pp - 1, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 2) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 1) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 1) + 0.02777777777777778 * eg_mat_fft(pp - 1, qq + 1) - 0.02083333333333333 * eg_mat_fft(pp, qq - 2) - 0.04166666666666667 * eg_mat_fft(pp, qq + 1) + 0.02777777777777778 * eg_mat_fft(pp + 1, qq + 1) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 1) + 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 2) - 0.01388888888888889 * eg_mat_fft(pp - 1, qq + 2) + 0.02083333333333333 * eg_mat_fft(pp, qq + 2) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) + 0.01388888888888889 * eg_mat_fft(pp + 1, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 2) + 0.006944444444444444 * eg_mat_fft(pp - 2, qq - 1) - 0.02777777777777778 * eg_mat_fft(pp - 1, qq - 1) + 0.04166666666666667 * eg_mat_fft(pp, qq - 1) - 0.02777777777777778 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(5, 3) = 0.0006944444444444444 * eg_mat_fft(pp - 2, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp - 1, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 1) + 0.001388888888888889 * eg_mat_fft(pp + 3, qq - 1) + 0.001388888888888889 * eg_mat_fft(pp - 2, qq + 1) - 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 1) + 0.006944444444444444 * eg_mat_fft(pp, qq - 2) + 0.01388888888888889 * eg_mat_fft(pp, qq + 1) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 1) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 1) - 0.001388888888888889 * eg_mat_fft(pp + 3, qq + 1) - 0.0006944444444444444 * eg_mat_fft(pp - 2, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp - 1, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 2) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) + 0.0006944444444444444 * eg_mat_fft(pp + 3, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq - 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 2) - 0.0006944444444444444 * eg_mat_fft(pp + 3, qq - 2) - 0.001388888888888889 * eg_mat_fft(pp - 2, qq - 1) + 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 1) - 0.01388888888888889 * eg_mat_fft(pp, qq - 1) + 0.01388888888888889 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 4) = 0.0003472222222222222 * eg_mat_fft(pp - 2, qq - 2) + 0.009027777777777778 * eg_mat_fft(pp - 1, qq - 2) - 0.001388888888888889 * eg_mat_fft(pp + 2, qq - 1) + 0.002083333333333333 * eg_mat_fft(pp - 2, qq) + 0.05416666666666667 * eg_mat_fft(pp - 1, qq) + 0.1375 * eg_mat_fft(pp, qq) + 0.05416666666666667 * eg_mat_fft(pp + 1, qq) + 0.002083333333333333 * eg_mat_fft(pp + 2, qq) - 0.001388888888888889 * eg_mat_fft(pp - 2, qq + 1) - 0.03611111111111111 * eg_mat_fft(pp - 1, qq + 1) + 0.02291666666666667 * eg_mat_fft(pp, qq - 2) - 0.09166666666666667 * eg_mat_fft(pp, qq + 1) - 0.03611111111111111 * eg_mat_fft(pp + 1, qq + 1) - 0.001388888888888889 * eg_mat_fft(pp + 2, qq + 1) + 0.0003472222222222222 * eg_mat_fft(pp - 2, qq + 2) + 0.009027777777777778 * eg_mat_fft(pp - 1, qq + 2) + 0.02291666666666667 * eg_mat_fft(pp, qq + 2) + 0.009027777777777778 * eg_mat_fft(pp + 1, qq + 2) + 0.0003472222222222222 * eg_mat_fft(pp + 2, qq + 2) + 0.009027777777777778 * eg_mat_fft(pp + 1, qq - 2) + 0.0003472222222222222 * eg_mat_fft(pp + 2, qq - 2) - 0.001388888888888889 * eg_mat_fft(pp - 2, qq - 1) - 0.03611111111111111 * eg_mat_fft(pp - 1, qq - 1) - 0.09166666666666667 * eg_mat_fft(pp, qq - 1) - 0.03611111111111111 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 4) = 0.1041666666666667 * eg_mat_fft(pp + 1, qq) - 0.01736111111111111 * eg_mat_fft(pp - 1, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 1) - 0.01041666666666667 * eg_mat_fft(pp - 2, qq) - 0.1041666666666667 * eg_mat_fft(pp - 1, qq) - 0.001736111111111111 * eg_mat_fft(pp - 2, qq - 2) + 0.01041666666666667 * eg_mat_fft(pp + 2, qq) + 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 1) + 0.06944444444444444 * eg_mat_fft(pp - 1, qq + 1) - 0.06944444444444444 * eg_mat_fft(pp + 1, qq + 1) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 1) - 0.001736111111111111 * eg_mat_fft(pp - 2, qq + 2) - 0.01736111111111111 * eg_mat_fft(pp - 1, qq + 2) + 0.01736111111111111 * eg_mat_fft(pp + 1, qq + 2) + 0.001736111111111111 * eg_mat_fft(pp + 2, qq + 2) + 0.01736111111111111 * eg_mat_fft(pp + 1, qq - 2) + 0.001736111111111111 * eg_mat_fft(pp + 2, qq - 2) + 0.006944444444444444 * eg_mat_fft(pp - 2, qq - 1) + 0.06944444444444444 * eg_mat_fft(pp - 1, qq - 1) - 0.06944444444444444 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(2, 4) = 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 2) + 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 2) - 0.01388888888888889 * eg_mat_fft(pp + 2, qq - 1) + 0.02083333333333333 * eg_mat_fft(pp - 2, qq) + 0.04166666666666667 * eg_mat_fft(pp - 1, qq) - 0.125 * eg_mat_fft(pp, qq) + 0.04166666666666667 * eg_mat_fft(pp + 1, qq) + 0.02083333333333333 * eg_mat_fft(pp + 2, qq) - 0.01388888888888889 * eg_mat_fft(pp - 2, qq + 1) - 0.02777777777777778 * eg_mat_fft(pp - 1, qq + 1) - 0.02083333333333333 * eg_mat_fft(pp, qq - 2) + 0.08333333333333333 * eg_mat_fft(pp, qq + 1) - 0.02777777777777778 * eg_mat_fft(pp + 1, qq + 1) - 0.01388888888888889 * eg_mat_fft(pp + 2, qq + 1) + 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 2) - 0.02083333333333333 * eg_mat_fft(pp, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq - 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 2) - 0.01388888888888889 * eg_mat_fft(pp - 2, qq - 1) - 0.02777777777777778 * eg_mat_fft(pp - 1, qq - 1) + 0.08333333333333333 * eg_mat_fft(pp, qq - 1) - 0.02777777777777778 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(3, 4) = 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 2) - 0.01388888888888889 * eg_mat_fft(pp + 2, qq - 1) - 0.02083333333333333 * eg_mat_fft(pp - 2, qq) + 0.04166666666666667 * eg_mat_fft(pp - 1, qq) - 0.04166666666666667 * eg_mat_fft(pp + 1, qq) + 0.02083333333333333 * eg_mat_fft(pp + 2, qq) + 0.01388888888888889 * eg_mat_fft(pp - 2, qq + 1) - 0.02777777777777778 * eg_mat_fft(pp - 1, qq + 1) + 0.02777777777777778 * eg_mat_fft(pp + 1, qq + 1) - 0.01388888888888889 * eg_mat_fft(pp + 2, qq + 1) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq - 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 2) + 0.01388888888888889 * eg_mat_fft(pp - 2, qq - 1) - 0.02777777777777778 * eg_mat_fft(pp - 1, qq - 1) + 0.02777777777777778 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(4, 4) = 0.001736111111111111 * eg_mat_fft(pp - 2, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 1) + 0.01041666666666667 * eg_mat_fft(pp - 2, qq) - 0.04166666666666667 * eg_mat_fft(pp - 1, qq) + 0.0625 * eg_mat_fft(pp, qq) - 0.04166666666666667 * eg_mat_fft(pp + 1, qq) + 0.01041666666666667 * eg_mat_fft(pp + 2, qq) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 1) + 0.02777777777777778 * eg_mat_fft(pp - 1, qq + 1) + 0.01041666666666667 * eg_mat_fft(pp, qq - 2) - 0.04166666666666667 * eg_mat_fft(pp, qq + 1) + 0.02777777777777778 * eg_mat_fft(pp + 1, qq + 1) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 1) + 0.001736111111111111 * eg_mat_fft(pp - 2, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 2) + 0.01041666666666667 * eg_mat_fft(pp, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 2) + 0.001736111111111111 * eg_mat_fft(pp + 2, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq - 2) + 0.001736111111111111 * eg_mat_fft(pp + 2, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq - 1) + 0.02777777777777778 * eg_mat_fft(pp - 1, qq - 1) - 0.04166666666666667 * eg_mat_fft(pp, qq - 1) + 0.02777777777777778 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(5, 4) = 0.001736111111111111 * eg_mat_fft(pp - 1, qq - 2) - 0.0003472222222222222 * eg_mat_fft(pp - 2, qq - 2) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq - 1) - 0.001388888888888889 * eg_mat_fft(pp + 3, qq - 1) - 0.002083333333333333 * eg_mat_fft(pp - 2, qq) + 0.01041666666666667 * eg_mat_fft(pp - 1, qq) - 0.02083333333333333 * eg_mat_fft(pp, qq) + 0.02083333333333333 * eg_mat_fft(pp + 1, qq) - 0.01041666666666667 * eg_mat_fft(pp + 2, qq) + 0.002083333333333333 * eg_mat_fft(pp + 3, qq) + 0.001388888888888889 * eg_mat_fft(pp - 2, qq + 1) - 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 1) - 0.003472222222222222 * eg_mat_fft(pp, qq - 2) + 0.01388888888888889 * eg_mat_fft(pp, qq + 1) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 1) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 1) - 0.001388888888888889 * eg_mat_fft(pp + 3, qq + 1) - 0.0003472222222222222 * eg_mat_fft(pp - 2, qq + 2) + 0.001736111111111111 * eg_mat_fft(pp - 1, qq + 2) - 0.003472222222222222 * eg_mat_fft(pp, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 1, qq + 2) - 0.001736111111111111 * eg_mat_fft(pp + 2, qq + 2) + 0.0003472222222222222 * eg_mat_fft(pp + 3, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp + 1, qq - 2) - 0.001736111111111111 * eg_mat_fft(pp + 2, qq - 2) + 0.0003472222222222222 * eg_mat_fft(pp + 3, qq - 2) + 0.001388888888888889 * eg_mat_fft(pp - 2, qq - 1) - 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 1) + 0.01388888888888889 * eg_mat_fft(pp, qq - 1) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(0, 5) = 0.0003472222222222222 * eg_mat_fft(pp + 2, qq - 1) - 0.001805555555555556 * eg_mat_fft(pp - 1, qq - 2) - 0.00006944444444444444 * eg_mat_fft(pp - 2, qq - 2) - 0.0006944444444444444 * eg_mat_fft(pp - 2, qq) - 0.01805555555555556 * eg_mat_fft(pp - 1, qq) - 0.04583333333333333 * eg_mat_fft(pp, qq) - 0.01805555555555556 * eg_mat_fft(pp + 1, qq) - 0.0006944444444444444 * eg_mat_fft(pp + 2, qq) + 0.0006944444444444444 * eg_mat_fft(pp - 2, qq + 1) + 0.01805555555555556 * eg_mat_fft(pp - 1, qq + 1) - 0.004583333333333333 * eg_mat_fft(pp, qq - 2) + 0.04583333333333333 * eg_mat_fft(pp, qq + 1) + 0.01805555555555556 * eg_mat_fft(pp + 1, qq + 1) + 0.0006944444444444444 * eg_mat_fft(pp + 2, qq + 1) - 0.0003472222222222222 * eg_mat_fft(pp - 2, qq + 2) - 0.009027777777777778 * eg_mat_fft(pp - 1, qq + 2) - 0.02291666666666667 * eg_mat_fft(pp, qq + 2) - 0.009027777777777778 * eg_mat_fft(pp + 1, qq + 2) - 0.0003472222222222222 * eg_mat_fft(pp + 2, qq + 2) - 0.001805555555555556 * eg_mat_fft(pp + 1, qq - 2) + 0.00006944444444444444 * eg_mat_fft(pp - 2, qq + 3) + 0.001805555555555556 * eg_mat_fft(pp - 1, qq + 3) + 0.004583333333333333 * eg_mat_fft(pp, qq + 3) + 0.001805555555555556 * eg_mat_fft(pp + 1, qq + 3) + 0.00006944444444444444 * eg_mat_fft(pp + 2, qq + 3) - 0.00006944444444444444 * eg_mat_fft(pp + 2, qq - 2) + 0.0003472222222222222 * eg_mat_fft(pp - 2, qq - 1) + 0.009027777777777778 * eg_mat_fft(pp - 1, qq - 1) + 0.02291666666666667 * eg_mat_fft(pp, qq - 1) + 0.009027777777777778 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(1, 5) = 0.0003472222222222222 * eg_mat_fft(pp - 2, qq - 2) + 0.003472222222222222 * eg_mat_fft(pp - 1, qq - 2) + 0.001736111111111111 * eg_mat_fft(pp + 2, qq - 1) + 0.003472222222222222 * eg_mat_fft(pp - 2, qq) + 0.03472222222222222 * eg_mat_fft(pp - 1, qq) - 0.03472222222222222 * eg_mat_fft(pp + 1, qq) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 1) - 0.03472222222222222 * eg_mat_fft(pp - 1, qq + 1) + 0.03472222222222222 * eg_mat_fft(pp + 1, qq + 1) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 1) + 0.001736111111111111 * eg_mat_fft(pp - 2, qq + 2) + 0.01736111111111111 * eg_mat_fft(pp - 1, qq + 2) - 0.01736111111111111 * eg_mat_fft(pp + 1, qq + 2) - 0.001736111111111111 * eg_mat_fft(pp + 2, qq + 2) - 0.003472222222222222 * eg_mat_fft(pp + 1, qq - 2) - 0.0003472222222222222 * eg_mat_fft(pp - 2, qq + 3) - 0.003472222222222222 * eg_mat_fft(pp - 1, qq + 3) + 0.003472222222222222 * eg_mat_fft(pp + 1, qq + 3) + 0.0003472222222222222 * eg_mat_fft(pp + 2, qq + 3) - 0.0003472222222222222 * eg_mat_fft(pp + 2, qq - 2) - 0.001736111111111111 * eg_mat_fft(pp - 2, qq - 1) - 0.01736111111111111 * eg_mat_fft(pp - 1, qq - 1) + 0.01736111111111111 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(2, 5) = 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 1) - 0.001388888888888889 * eg_mat_fft(pp - 1, qq - 2) - 0.0006944444444444444 * eg_mat_fft(pp - 2, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq) - 0.01388888888888889 * eg_mat_fft(pp - 1, qq) + 0.04166666666666667 * eg_mat_fft(pp, qq) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq) + 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 1) + 0.01388888888888889 * eg_mat_fft(pp - 1, qq + 1) + 0.004166666666666667 * eg_mat_fft(pp, qq - 2) - 0.04166666666666667 * eg_mat_fft(pp, qq + 1) + 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 1) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 1) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 2) + 0.02083333333333333 * eg_mat_fft(pp, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 2) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) - 0.001388888888888889 * eg_mat_fft(pp + 1, qq - 2) + 0.0006944444444444444 * eg_mat_fft(pp - 2, qq + 3) + 0.001388888888888889 * eg_mat_fft(pp - 1, qq + 3) - 0.004166666666666667 * eg_mat_fft(pp, qq + 3) + 0.001388888888888889 * eg_mat_fft(pp + 1, qq + 3) + 0.0006944444444444444 * eg_mat_fft(pp + 2, qq + 3) - 0.0006944444444444444 * eg_mat_fft(pp + 2, qq - 2) + 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 1) + 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 1) - 0.02083333333333333 * eg_mat_fft(pp, qq - 1) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(3, 5) = 0.0006944444444444444 * eg_mat_fft(pp - 2, qq - 2) - 0.001388888888888889 * eg_mat_fft(pp - 1, qq - 2) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq - 1) + 0.006944444444444444 * eg_mat_fft(pp - 2, qq) - 0.01388888888888889 * eg_mat_fft(pp - 1, qq) + 0.01388888888888889 * eg_mat_fft(pp + 1, qq) - 0.006944444444444444 * eg_mat_fft(pp + 2, qq) - 0.006944444444444444 * eg_mat_fft(pp - 2, qq + 1) + 0.01388888888888889 * eg_mat_fft(pp - 1, qq + 1) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 1) + 0.006944444444444444 * eg_mat_fft(pp + 2, qq + 1) + 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 2) - 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 2) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 2) + 0.001388888888888889 * eg_mat_fft(pp + 1, qq - 2) - 0.0006944444444444444 * eg_mat_fft(pp - 2, qq + 3) + 0.001388888888888889 * eg_mat_fft(pp - 1, qq + 3) - 0.001388888888888889 * eg_mat_fft(pp + 1, qq + 3) + 0.0006944444444444444 * eg_mat_fft(pp + 2, qq + 3) - 0.0006944444444444444 * eg_mat_fft(pp + 2, qq - 2) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq - 1) + 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 1) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(4, 5) = 0.001388888888888889 * eg_mat_fft(pp - 1, qq - 2) - 0.0003472222222222222 * eg_mat_fft(pp - 2, qq - 2) + 0.001736111111111111 * eg_mat_fft(pp + 2, qq - 1) - 0.003472222222222222 * eg_mat_fft(pp - 2, qq) + 0.01388888888888889 * eg_mat_fft(pp - 1, qq) - 0.02083333333333333 * eg_mat_fft(pp, qq) + 0.01388888888888889 * eg_mat_fft(pp + 1, qq) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq) + 0.003472222222222222 * eg_mat_fft(pp - 2, qq + 1) - 0.01388888888888889 * eg_mat_fft(pp - 1, qq + 1) - 0.002083333333333333 * eg_mat_fft(pp, qq - 2) + 0.02083333333333333 * eg_mat_fft(pp, qq + 1) - 0.01388888888888889 * eg_mat_fft(pp + 1, qq + 1) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 1) - 0.001736111111111111 * eg_mat_fft(pp - 2, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp - 1, qq + 2) - 0.01041666666666667 * eg_mat_fft(pp, qq + 2) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 2) - 0.001736111111111111 * eg_mat_fft(pp + 2, qq + 2) + 0.001388888888888889 * eg_mat_fft(pp + 1, qq - 2) + 0.0003472222222222222 * eg_mat_fft(pp - 2, qq + 3) - 0.001388888888888889 * eg_mat_fft(pp - 1, qq + 3) + 0.002083333333333333 * eg_mat_fft(pp, qq + 3) - 0.001388888888888889 * eg_mat_fft(pp + 1, qq + 3) + 0.0003472222222222222 * eg_mat_fft(pp + 2, qq + 3) - 0.0003472222222222222 * eg_mat_fft(pp + 2, qq - 2) + 0.001736111111111111 * eg_mat_fft(pp - 2, qq - 1) - 0.006944444444444444 * eg_mat_fft(pp - 1, qq - 1) + 0.01041666666666667 * eg_mat_fft(pp, qq - 1) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq - 1);
					interpcoef_mat.eg_mat[pp][qq].InterpCoef_mat(5, 5) = 0.00006944444444444444 * eg_mat_fft(pp - 2, qq - 2) - 0.0003472222222222222 * eg_mat_fft(pp - 1, qq - 2) - 0.001736111111111111 * eg_mat_fft(pp + 2, qq - 1) + 0.0003472222222222222 * eg_mat_fft(pp + 3, qq - 1) + 0.0006944444444444444 * eg_mat_fft(pp - 2, qq) - 0.003472222222222222 * eg_mat_fft(pp - 1, qq) + 0.006944444444444444 * eg_mat_fft(pp, qq) - 0.006944444444444444 * eg_mat_fft(pp + 1, qq) + 0.003472222222222222 * eg_mat_fft(pp + 2, qq) - 0.0006944444444444444 * eg_mat_fft(pp + 3, qq) - 0.0006944444444444444 * eg_mat_fft(pp - 2, qq + 1) + 0.003472222222222222 * eg_mat_fft(pp - 1, qq + 1) + 0.0006944444444444444 * eg_mat_fft(pp, qq - 2) - 0.006944444444444444 * eg_mat_fft(pp, qq + 1) + 0.006944444444444444 * eg_mat_fft(pp + 1, qq + 1) - 0.003472222222222222 * eg_mat_fft(pp + 2, qq + 1) + 0.0006944444444444444 * eg_mat_fft(pp + 3, qq + 1) + 0.0003472222222222222 * eg_mat_fft(pp - 2, qq + 2) - 0.001736111111111111 * eg_mat_fft(pp - 1, qq + 2) + 0.003472222222222222 * eg_mat_fft(pp, qq + 2) - 0.003472222222222222 * eg_mat_fft(pp + 1, qq + 2) + 0.001736111111111111 * eg_mat_fft(pp + 2, qq + 2) - 0.0003472222222222222 * eg_mat_fft(pp + 3, qq + 2) - 0.0006944444444444444 * eg_mat_fft(pp + 1, qq - 2) - 0.00006944444444444444 * eg_mat_fft(pp - 2, qq + 3) + 0.0003472222222222222 * eg_mat_fft(pp - 1, qq + 3) - 0.0006944444444444444 * eg_mat_fft(pp, qq + 3) + 0.0006944444444444444 * eg_mat_fft(pp + 1, qq + 3) - 0.0003472222222222222 * eg_mat_fft(pp + 2, qq + 3) + 0.00006944444444444444 * eg_mat_fft(pp + 3, qq + 3) + 0.0003472222222222222 * eg_mat_fft(pp + 2, qq - 2) - 0.00006944444444444444 * eg_mat_fft(pp + 3, qq - 2) - 0.0003472222222222222 * eg_mat_fft(pp - 2, qq - 1) + 0.001736111111111111 * eg_mat_fft(pp - 1, qq - 1) - 0.003472222222222222 * eg_mat_fft(pp, qq - 1) + 0.003472222222222222 * eg_mat_fft(pp + 1, qq - 1);

					interpcoef_mat.eg_mat[pp][qq].valid = true;
					interpcoef_mat.valid_mat[pp][qq] = true;
				}
				});
		}
			break;
		}
	}

	void Image2D::get_hess()
	{
		float Num_weight = 0;
		int duak_R = DIC_P.radius * DIC_P.radius;
		Eigen::MatrixXf Cross_matrix = Eigen::MatrixXf::Zero(DIC_P.radius * 2 + 1, DIC_P.radius * 2 + 1);
		for (int pp = -DIC_P.radius; pp < DIC_P.radius + 1; ++pp)
		{
			for (int qq = -DIC_P.radius; qq < DIC_P.radius + 1; ++qq)
			{
				if (DIC_P.area_type == Window_Cross_type::Circle_type)
				{
					if ((pp * pp + qq * qq) <= duak_R)
					{
						Cross_matrix(pp + DIC_P.radius, qq + DIC_P.radius) = 1;
						Num_weight += 1.0;
					}
					else
					{
						Cross_matrix(pp + DIC_P.radius, qq + DIC_P.radius) = 0;
					}
				}
				if (DIC_P.area_type == Window_Cross_type::Square_type)
				{
					Cross_matrix(pp + DIC_P.radius, qq + DIC_P.radius) = 1;
					Num_weight += 1.0;
				}
			}
		}

		std::vector<int> index_x;
		std::vector<int> index_y;
		for (int ii = DIC_P.radius; ii < (eg_mat.rows() - DIC_P.radius); ++ii)
		{
			for (int jj = DIC_P.radius; jj < (eg_mat.cols() - DIC_P.radius); ++jj)
			{
				if (mask_mat.eg_mat(ii, jj))
				{
					if (hess_mat.at_hess_valid(ii, jj) == false)
					{
						hess_mat.alloc_mem_hess(ii, jj);
					}
					index_x.push_back(ii);
					index_y.push_back(jj);
				}
			}
		}
		tbb::parallel_for(size_t(0), index_x.size(), [&](size_t i) {
			if (!need_stop) {
				get_hess_pixel(&eg_mat, index_x[i], index_y[i], &interpcoef_mat, DIC_P.radius, Cross_matrix, Num_weight, &hess_mat);
			}
			});
	}
	void Image2D::get_hess_pixel(Eigen::MatrixXf* value_mat, int pixel_x, int pixel_y, Image2D_InterpCoef* bic_var, int window_R, Eigen::MatrixXf Cross_matrix, int Num_weight, Image2D_Hess* hess)
	{
		int ii = pixel_x;
		int jj = pixel_y;

		float mean_value = 0;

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
		float dev_val = 0;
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
		if (sqrt(dev_val/ Num_weight) < std::numeric_limits<float>::epsilon())
		{
			hess->at_hess(ii, jj).dev_val = NAN;
			return;
		}
		dev_val = 1.0 / sqrt(dev_val);
		hess->at_hess(ii, jj).dev_val = dev_val;

		float delta_x, delta_y;
#ifdef Mixed_acu
		hess->at_hess(ii, jj).Hess_mat = Matrix6d::Zero(6, 6);
#else
		hess->at_hess(ii, jj).Hess_mat = Matrix6f::Zero(6, 6);
#endif 
		float dv, du, dvp1, dup1, dvp2, dup2;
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
	void Image2D::get_hess2()
	{
		//for (int ii = 0; ii < eg_mat.rows(); ++ii)
		//{
		//	for (int jj = 0; jj < eg_mat.cols(); ++jj)
		//	{
		//		hess->at_hess2(ii, jj).valid = false;
		//	}
		//}
		//get_hess2();
		float Num_weight = 0;
		int duak_R = DIC_P.radius * DIC_P.radius;
		Eigen::MatrixXf Cross_matrix = Eigen::MatrixXf::Zero(DIC_P.radius * 2 + 1, DIC_P.radius * 2 + 1);
		for (int pp = -DIC_P.radius; pp < DIC_P.radius + 1; ++pp)
		{
			for (int qq = -DIC_P.radius; qq < DIC_P.radius + 1; ++qq)
			{
				if (DIC_P.area_type == Window_Cross_type::Circle_type)
				{
					if ((pp * pp + qq * qq) <= duak_R)
					{
						Cross_matrix(pp + DIC_P.radius, qq + DIC_P.radius) = 1;
						Num_weight += 1.0;
					}
					else
					{
						Cross_matrix(pp + DIC_P.radius, qq + DIC_P.radius) = 0;
					}
				}
				if (DIC_P.area_type == Window_Cross_type::Square_type)
				{
					Cross_matrix(pp + DIC_P.radius, qq + DIC_P.radius) = 1;
					Num_weight += 1.0;
				}
			}
		}


		std::vector<int> index_x;
		std::vector<int> index_y;
		for (int ii = DIC_P.radius; ii < (eg_mat.rows() - DIC_P.radius); ++ii)
		{
			for (int jj = DIC_P.radius; jj < (eg_mat.cols() - DIC_P.radius); ++jj)
			{
				if (mask_mat.eg_mat(ii, jj))
				{
					if (hess_mat.at_hess2_valid(ii, jj) == false)
					{
						hess_mat.alloc_mem_hess2(ii, jj);
					}
					index_x.push_back(ii);
					index_y.push_back(jj);
				}
			}
		}
		tbb::parallel_for(size_t(0), index_x.size(), [&](size_t i) {
			if (!need_stop) {
				get_hess_pixel2(&eg_mat, index_x[i], index_y[i], &interpcoef_mat, DIC_P.radius, Cross_matrix, Num_weight, &hess_mat);
			}
			});
	}
	void Image2D::get_hess_pixel2(Eigen::MatrixXf* value_mat, int pixel_x, int pixel_y, Image2D_InterpCoef* bic_var, int window_R, Eigen::MatrixXf Cross_matrix, int Num_weight, Image2D_Hess* hess)
	{
		int ii = pixel_x;
		int jj = pixel_y;

		float mean_value = 0;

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
		float dev_val = 0;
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
		if (sqrt(dev_val / Num_weight) < std::numeric_limits<float>::epsilon())
		{
			hess->at_hess2(ii, jj).dev_val = NAN;
			return;
		}
		dev_val = 1.0 / sqrt(dev_val);
		hess->at_hess2(ii, jj).dev_val = dev_val;

		float delta_x, delta_y;

#ifdef Mixed_acu
		hess->at_hess2(ii, jj).Hess_mat = Matrix12d::Zero(12, 12);
#else
		hess->at_hess2(ii, jj).Hess_mat = Matrix12f::Zero(12, 12);
#endif 
		float dv, du, dvp1, dup1, dvp2, dup2;
		float dvp3, dup3, dvp4, dup4;
		float dvp5, dup5, dvp6, dup6;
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

	void Image2D::get_bicvar_gpu()
	{
		int data_size_rows = eg_mat.rows();
		int data_size_cols = eg_mat.cols();
		Get_Bicvar_gpu_float(eg_mat.data(), interpcoef_mat.eg_mat[0], eg_mat.cols(), eg_mat.rows(), DIC_P.interpolation_base);
		for (int ii = 0; ii < data_size_rows * data_size_cols;ii++)
		{
			interpcoef_mat.valid_mat[0][ii] = interpcoef_mat.eg_mat[0][ii].valid;
		}
	}
	void Image2D::get_hess_gpu()
	{
		for (int ii = DIC_P.radius; ii < (eg_mat.rows() - DIC_P.radius); ++ii)
		{
			for (int jj = DIC_P.radius; jj < (eg_mat.cols() - DIC_P.radius); ++jj)
			{
				if (mask_mat.eg_mat(ii, jj))
				{
					if (hess_mat.at_hess_valid(ii, jj) == false)
					{
						hess_mat.alloc_mem_hess(ii, jj);
					}
				}
			}
		}
		Get_Hess_gpu_float(eg_mat.data(), interpcoef_mat.eg_mat[0], hess_mat.eg_mat_pool_1, hess_mat.eg_mat_loc_1, DIC_P.area_type, eg_mat.cols(), eg_mat.rows(), DIC_P.radius);
		for (int ii = 0; ii < eg_mat.rows() * eg_mat.cols(); ii++)
		{
			interpcoef_mat.valid_mat[0][ii] = interpcoef_mat.eg_mat[0][ii].valid;
		}
	}
	void Image2D::get_hess2_gpu()
	{
		for (int ii = DIC_P.radius; ii < (eg_mat.rows() - DIC_P.radius); ++ii)
		{
			for (int jj = DIC_P.radius; jj < (eg_mat.cols() - DIC_P.radius); ++jj)
			{
				if (mask_mat.eg_mat(ii, jj))
				{
					if (hess_mat.at_hess2_valid(ii, jj) == false)
					{
						hess_mat.alloc_mem_hess2(ii, jj);
					}
				}
			}
		}
		Get_Hess2_gpu_float(eg_mat.data(), interpcoef_mat.eg_mat[0], hess_mat.eg_mat_pool_2, hess_mat.eg_mat_loc_2, DIC_P.area_type, eg_mat.cols(), eg_mat.rows(), DIC_P.radius);
		for (int ii = 0; ii < eg_mat.rows() * eg_mat.cols(); ii++)
		{
			interpcoef_mat.valid_mat[0][ii] = interpcoef_mat.eg_mat[0][ii].valid;
		}
	}



	//void Image2D::get_statistic_gpu(Eigen::MatrixXf* value_mat, int window_R, Image2D_Mean* mean_mat, Window_Cross_type cross)
	//{
	//	int data_size_rows = eg_mat.rows();
	//	int data_size_cols = eg_mat.cols();
	//	Get_Mean_float(eg_mat.data(), mean_mat->eg_mat[0], data_size_cols, data_size_rows, window_R, 1, cross);
	//}
	float Image2D::kahanSum_float(std::vector<float> nums)
	{
		float sum = 0.0f;
		float c = 0.0f;
		for (auto num : nums) {
			float y = num - c;
			float t = sum + y;
			c = (t - sum) - y;
			sum = t;
		}
		return sum;
	}
}
