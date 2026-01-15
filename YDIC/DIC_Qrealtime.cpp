#include "DIC_Qrealtime.h"
#include <qdir.h>
#include <qcryptographichash.h>
#include <zlib.h>
#include <chrono>
#include <iostream>
#include <iomanip>
#include <vector>
#include <cstdint>
#include <cstring>


Save_2dThread::Save_2dThread(int read_data_modes)
{
	read_data_mode = read_data_modes;
}
Save_2dThread::~Save_2dThread() 
{
}
void Save_2dThread::convert_simple_result_2D(std::vector<DIC_Result_2D_struct*> result, DIC_Simple_Result_2D_struct* result_sim, int wid, int hei, int inter)
{
	for (int ii = 0; ii < result.size(); ii++)
	{
		for (int jj = 0; jj < Mem_Pool_Size; jj++)
		{
			int cur_number = ii * Mem_Pool_Size + jj;
			if (result[ii][jj].valid)
			{
				result_sim[cur_number].Cur_pixel = result[ii][jj].Cur_pixel;
				result_sim[cur_number].Displace_pixel = result[ii][jj].Displace_pixel;
				result_sim[cur_number].NCC = result[ii][jj].NCC;
				result_sim[cur_number].valid_e = result[ii][jj].valid_e;
				if (result[ii][jj].valid_e)
				{
					result_sim[cur_number].Exx = result[ii][jj].Exx;
					result_sim[cur_number].Exy = result[ii][jj].Exy;
					result_sim[cur_number].Eyy = result[ii][jj].Eyy;
					result_sim[cur_number].E1 = result[ii][jj].E1;
					result_sim[cur_number].E2 = result[ii][jj].E2;
					result_sim[cur_number].error_e = result[ii][jj].error_e;
				}
				result_sim[cur_number].iter = result[ii][jj].iter;
			}
			else
			{
				result_sim[cur_number].iter = 0;
			}
		}
	}
}
void Save_2dThread::run()
{
	auto pop_fail_and_continue = [&](bool mark_fail = true) {
		if (mark_fail) save_fail = true;
		if (!result_list.empty() && result_list[0] != nullptr) { delete result_list[0]; result_list[0] = nullptr; }
		if (!index_list.empty())     index_list.erase(index_list.begin());
		if (!save_path_list.empty()) save_path_list.erase(save_path_list.begin());
		if (!interval_list.empty())  interval_list.erase(interval_list.begin());
		if (!name_list.empty())      name_list.erase(name_list.begin());
		if (!result_list.empty())    result_list.erase(result_list.begin());
		if (!im_st.empty())    im_st.erase(im_st.begin());
		if (!point.empty())    point.erase(point.begin());
		};

	while (1)
	{
		if (need_stop && save_path_list.empty())
			break;

		if (save_path_list.empty()) {
			msleep(2);
			continue;
		}

		// ---------- 目录 ----------
		QString log_dir = save_path_list[0];
		QDir dir(log_dir);
		if (!dir.exists()) {
			if (!dir.mkdir(log_dir)) {
				pop_fail_and_continue(true);
				continue;
			}
		}

		// ---------- 文件名（index + md5 + .dicre） ----------
		QByteArray md5;
		if (read_data_mode == 2)
		{
			md5 = QCryptographicHash::hash(std::string(name_list[0].toUtf8()
				+ QString::number(point[0]).toUtf8()), QCryptographicHash::Md5).toHex();
		}
		else
		{
			md5 = QCryptographicHash::hash(name_list[0].toUtf8(), QCryptographicHash::Md5).toHex();
		}

		QString filePath = log_dir + QDir::separator()
			+ QString("%1").arg(index_list[0], 16, 10, QLatin1Char('0'))
			+ md5 + ".dicre";

		FILE* file = nullptr;
		errno_t ferr = _wfopen_s(&file, filePath.toStdWString().c_str(), L"wb");
		if (ferr != 0 || !file) {
			pop_fail_and_continue(true);
			continue;
		}

		auto* R = result_list[0];
		if (R == nullptr) {
			fclose(file);
			pop_fail_and_continue(true);
			continue;
		}

		const int W = R->width;
		const int H = R->height;
		const int WH = W * H;
		const int pool_size = static_cast<int>(R->eg_mat_pool.size());
		const int sim_count = pool_size * Mem_Pool_Size;

		// ---------- 尺寸 ----------
		const size_t pool_bytes = sizeof(unsigned short) * size_t(WH);
		const size_t mem_bytes = sizeof(unsigned short) * size_t(WH);
		const size_t pm_bytes = sizeof(bool) * size_t(WH);
		const size_t sim_bytes = sizeof(DIC_Simple_Result_2D_struct) * size_t(sim_count);

		const size_t uncompressed_bytes_total =
			pool_bytes + mem_bytes + pm_bytes + sim_bytes;

		QByteArray nameData = name_list[0].toUtf8();
		int length = nameData.size();
		// ---------- 头部大小 ----------
		const size_t header_core =
			sizeof(int)
			+ sizeof(int)
			+ length
			+ sizeof(int)
			+ sizeof(size_t)
			+ sizeof(Image_Struct)
			+ sizeof(R->interval)
			+ sizeof(R->interval_N)
			+ sizeof(R->height)
			+ sizeof(R->width)
			+ sizeof(unsigned short)  // mem_index_eg
			+ sizeof(unsigned short)  // pool_index_eg
			+ sizeof(int);
		// pool_size 
		const size_t header_extra = sizeof(uint32_t) + sizeof(uint32_t); // uncompressed_size, compressed_size
		const size_t header_bytes = header_core + header_extra;

		// ---------- 一块内存：header 预留 + sim_result 区 ----------
		std::unique_ptr<unsigned char[]> block(new (std::nothrow) unsigned char[header_bytes + sim_bytes]);
		if (!block) {
			fclose(file);
			pop_fail_and_continue(true);
			continue;
		}

		unsigned char* header_ptr = block.get();
		DIC_Simple_Result_2D_struct* sim_result =
			reinterpret_cast<DIC_Simple_Result_2D_struct*>(header_ptr + header_bytes);

		// 直接把 eg_mat_pool 转为简化结果写到 sim_result 区，避免中间拷贝
		convert_simple_result_2D(R->eg_mat_pool, sim_result, W, H, interval_list[0]);

		// ---------- 用 memcpy 组装头部 ----------
		unsigned char* hp = header_ptr;
		auto copy_field = [&](const void* src, size_t n) {
			memcpy(hp, src, n);
			hp += n;
			};
		int VIEWNUMBER = 1;
		copy_field(&VIEWNUMBER, sizeof(int));
		copy_field(&read_data_mode, sizeof(read_data_mode));
		copy_field(&length, sizeof(int));
		copy_field(nameData.constData(), length);
		copy_field(&point[0], sizeof(point[0]));
		copy_field(&im_st[0], sizeof(im_st[0]));
		copy_field(&R->interval, sizeof(R->interval));
		copy_field(&R->interval_N, sizeof(R->interval_N));
		copy_field(&R->height, sizeof(R->height));
		copy_field(&R->width, sizeof(R->width));
		copy_field(&R->mem_index_eg, sizeof(unsigned short));
		copy_field(&R->pool_index_eg, sizeof(unsigned short));
		copy_field(&pool_size, sizeof(int));

		const size_t offset_uncompressed_u32 = size_t(hp - header_ptr);
		uint32_t uncompressed_u32 = static_cast<uint32_t>(uncompressed_bytes_total);
		uint32_t compressed_u32 = 0;
		copy_field(&uncompressed_u32, sizeof(uint32_t)); // 先写未压缩长度
		copy_field(&compressed_u32, sizeof(uint32_t)); // 压缩长度稍后回填

		// ---------- 写 header ----------
		if (fwrite(header_ptr, 1, header_bytes, file) != header_bytes) {
			fclose(file);
			pop_fail_and_continue(true);
			continue;
		}

		// ---------- zlib 最快压缩，流式写出 ----------
		z_stream zs; memset(&zs, 0, sizeof(zs));
		int zret = deflateInit(&zs, Z_BEST_SPEED);
		if (zret != Z_OK) {
			fclose(file);
			pop_fail_and_continue(true);
			continue;
		}

		constexpr size_t OUT_CHUNK = 1u << 15; // 32KB
		std::unique_ptr<unsigned char[]> outbuf(new unsigned char[OUT_CHUNK]);

		auto deflate_feed = [&](const void* data, size_t len, int flush_flag) -> bool {
			zs.next_in = reinterpret_cast<Bytef*>(const_cast<void*>(data));
			zs.avail_in = static_cast<uInt>(len);

			while (zs.avail_in > 0 || flush_flag == Z_FINISH) {
				zs.next_out = outbuf.get();
				zs.avail_out = static_cast<uInt>(OUT_CHUNK);

				int ret = deflate(&zs, (zs.avail_in > 0) ? Z_NO_FLUSH : flush_flag);
				if (ret == Z_STREAM_ERROR) return false;

				size_t have = OUT_CHUNK - zs.avail_out;
				if (have > 0) {
					if (fwrite(outbuf.get(), 1, have, file) != have) return false;
					compressed_u32 += static_cast<uint32_t>(have);
				}

				if (ret == Z_STREAM_END) break;
				if (zs.avail_in == 0 && flush_flag != Z_FINISH) break;
			}
			return true;
			};

		bool ok = true;
		if (ok) ok = deflate_feed(R->pool_mat[0], pool_bytes, 0);
		if (ok) ok = deflate_feed(R->mem_mat[0], mem_bytes, 0);
		if (ok) ok = deflate_feed(R->pm_mat[0], pm_bytes, 0);
		if (ok) ok = deflate_feed(sim_result, sim_bytes, Z_FINISH);

		int endret = deflateEnd(&zs);
		ok = ok && (endret == Z_OK);

		if (!ok) {
			fclose(file);
			pop_fail_and_continue(true);
			continue;
		}

		// ---------- 回填压缩长度 ----------
		if (fseek(file, static_cast<long>(offset_uncompressed_u32 + sizeof(uint32_t)), SEEK_SET) != 0
			|| fwrite(&compressed_u32, sizeof(uint32_t), 1, file) != 1)
		{
			fclose(file);
			pop_fail_and_continue(true);
			continue;
		}


		fclose(file);

		// ---------- 弹出当前任务 ----------
		delete result_list[0]; result_list[0] = nullptr;
		index_list.erase(index_list.begin());
		save_path_list.erase(save_path_list.begin());
		interval_list.erase(interval_list.begin());
		name_list.erase(name_list.begin());
		result_list.erase(result_list.begin());
		im_st.erase(im_st.begin());
		point.erase(point.begin());
	}
}
void Save_2dThread::get_save_2d_result(QString save_path, int index, QString name, DIC::Image2D_Result* result, int interval, size_t points, Image_Struct im_sts)
{
	save_path_list.push_back(save_path);
	index_list.push_back(index);
	name_list.push_back(name);
	result_list.push_back(result);
	interval_list.push_back(interval);
	point.push_back(points);
	im_st.push_back(im_sts);
}

Save_3dThread::Save_3dThread(int read_data_modes, int View_numbers)
{
	read_data_mode = read_data_modes;
	View_number = View_numbers;
}
Save_3dThread::~Save_3dThread()
{
}
void Save_3dThread::convert_simple_result_3D(std::vector<DIC_Result_3D_struct*> result, DIC_Simple_Result_3D_struct* result_sim, int wid, int hei, int inter)
{
	for (int ii = 0; ii < result.size(); ii++)
	{
		for (int jj = 0; jj < Mem_Pool_Size; jj++)
		{
			int cur_number = ii * Mem_Pool_Size + jj;
			if (result[ii][jj].valid)
			{
				result_sim[cur_number].valid = true;
				result_sim[cur_number].valid_e = false;
				result_sim[cur_number].valid_d = false;
				result_sim[cur_number].Cur_xyz = result[ii][jj].Cur_xyz;
				result_sim[cur_number].Displace_pixel = result[ii][jj].View[0].Displace_pixel;
				result_sim[cur_number].Iter_2d = result[ii][jj].Iter_2d;
				result_sim[cur_number].Iter_3d = result[ii][jj].Iter_3d;
				result_sim[cur_number].NCC_2d = result[ii][jj].NCC_2d;
				result_sim[cur_number].NCC_3d = result[ii][jj].NCC_3d;
				result_sim[cur_number].valid_d = result[ii][jj].valid_d;
				for (int ps = 0; ps < MAX_DIC_VIEW; ps++)
				{
					if (result[ii][jj].View[ps].valid)
					{
						result_sim[cur_number].View[ps].Cur_pixel = result[ii][jj].View[ps].Cur_pixel;
						result_sim[cur_number].View[ps].iter = result[ii][jj].View[ps].iter;
						result_sim[cur_number].View[ps].NCC = result[ii][jj].View[ps].NCC;
					}
				}

				if (result[ii][jj].valid_d)
				{
					result_sim[cur_number].Displace_xyz = result[ii][jj].Displace_xyz;
				}
				result_sim[cur_number].valid_e = result[ii][jj].valid_e;
				if (result[ii][jj].valid_e)
				{
					result_sim[cur_number].Exx = result[ii][jj].Exx;
					result_sim[cur_number].Exy = result[ii][jj].Exy;
					result_sim[cur_number].Eyy = result[ii][jj].Eyy;
					result_sim[cur_number].E1 = result[ii][jj].E1;
					result_sim[cur_number].E2 = result[ii][jj].E2;
					result_sim[cur_number].error_e = result[ii][jj].error_e;
				}
			} 
			else
			{
				result_sim[cur_number].valid = false;
			}
		}
	}
}
void Save_3dThread::run()
{
	// 线程主循环
	while (1)
	{
		if (need_stop && save_path_list.empty())
			break;

		if (save_path_list.empty())
		{
			msleep(2);
			continue;
		}

		// ---------- 取当前任务 ----------
		QString log_dir = save_path_list[0];
		QDir dir(log_dir);
		if (!dir.exists())
		{
			if (!dir.mkdir(log_dir))
			{
				// 目录创建失败：标记失败并弹出队列
				save_fail = true;
				if (result_list[0] != nullptr) { delete result_list[0]; result_list[0] = nullptr; }
				index_list.erase(index_list.begin());
				save_path_list.erase(save_path_list.begin());
				interval_list.erase(interval_list.begin());
				name_list.erase(name_list.begin());
				result_list.erase(result_list.begin());
				im_st.erase(im_st.begin());
				point.erase(point.begin());
				continue;
			}
		}

		// 生成文件名（index + md5 + .dicre）
		QByteArray md5;
		if (read_data_mode == 2)
		{
			md5 = QCryptographicHash::hash(std::string(name_list[0][0].toUtf8()
				+ QString::number(point[0][0]).toUtf8()), QCryptographicHash::Md5).toHex();
		}
		else
		{
			md5 = QCryptographicHash::hash(name_list[0][0].toUtf8(), QCryptographicHash::Md5).toHex();
		}
		QString filePath = log_dir + QDir::separator()
			+ QString("%1").arg(index_list[0], 16, 10, QLatin1Char('0'))
			+ md5 + ".dicre";

		FILE* file = nullptr; 
		errno_t ferr = _wfopen_s(&file, filePath.toStdWString().c_str(), L"wb");
		if (ferr != 0 || !file)
		{
			save_fail = true;
			if (result_list[0] != nullptr) { delete result_list[0]; result_list[0] = nullptr; }
			index_list.erase(index_list.begin());
			save_path_list.erase(save_path_list.begin());
			interval_list.erase(interval_list.begin());
			name_list.erase(name_list.begin());
			result_list.erase(result_list.begin());
			im_st.erase(im_st.begin());
			point.erase(point.begin());
			continue;
		}
		auto* R = result_list[0];
		const int W = R->width;
		const int H = R->height;
		const int WH = W * H;
		const int pool_size = static_cast<int>(R->eg_mat_pool.size());
		const int sim_count = pool_size * Mem_Pool_Size;

		// ---------- 计算需要压缩的数据体积 ----------
		const size_t pool_bytes = sizeof(unsigned short) * size_t(WH);
		const size_t mem_bytes = sizeof(unsigned short) * size_t(WH);
		const size_t pm_bytes = sizeof(bool) * size_t(WH);
		const size_t sim_bytes = sizeof(DIC_Simple_Result_3D_struct) * size_t(sim_count);

		const size_t uncompressed_bytes_total =
			pool_bytes + mem_bytes + pm_bytes + sim_bytes;
		std::vector<QByteArray> nameData(View_number);
		std::vector<int> length(View_number);
		int sum_length = 0;
		for(int ii=0;ii<View_number;ii++)
		{
			nameData[ii] = name_list[0][ii].toUtf8();
			length[ii] = nameData[ii].size();
			sum_length += length[ii];
		}
		// ---------- 头部大小 ----------
		const size_t header_core =
			sizeof(int)
			+ sizeof(int)
			+ sizeof(int) * View_number
			+ sum_length
			+ sizeof(size_t) * View_number
			+ sizeof(Image_Struct) * View_number
			+ sizeof(R->interval)
			+ sizeof(R->interval_N)
			+ sizeof(R->height)
			+ sizeof(R->width)
			+ sizeof(unsigned short)  // mem_index_eg
			+ sizeof(unsigned short)  // pool_index_eg
			+ sizeof(int);

		const size_t header_extra = sizeof(uint32_t) + sizeof(uint32_t);
		const size_t header_bytes = header_core + header_extra;

		std::unique_ptr<unsigned char[]> block(new (std::nothrow) unsigned char[header_bytes + sim_bytes]);
		if (!block)
		{
			fclose(file);
			save_fail = true;

			if (result_list[0] != nullptr) { delete result_list[0]; result_list[0] = nullptr; }
			index_list.erase(index_list.begin());
			save_path_list.erase(save_path_list.begin());
			interval_list.erase(interval_list.begin());
			name_list.erase(name_list.begin());
			result_list.erase(result_list.begin());
			im_st.erase(im_st.begin());
			point.erase(point.begin());
			continue;
		}

		unsigned char* header_ptr = block.get();
		DIC_Simple_Result_3D_struct* sim_result =
			reinterpret_cast<DIC_Simple_Result_3D_struct*>(header_ptr + header_bytes);

		// 将 eg_mat_pool 转为简化结果，直接写到“头部之后”的 sim_result 区域
		convert_simple_result_3D(R->eg_mat_pool, sim_result, W, H, interval_list[0]);

		// ---------- 用 memcpy 依次把标量头部字段拷到 header ----------
		unsigned char* hp = header_ptr;
		auto copy_field = [&](const void* src, size_t n) {
			memcpy(hp, src, n);
			hp += n;
			};
		copy_field(&View_number, sizeof(int));
		copy_field(&read_data_mode, sizeof(read_data_mode));
		for (int ii = 0; ii < View_number; ii++)
		{
			copy_field(&length[ii], sizeof(int));
			copy_field(nameData[ii].constData(), length[ii]);
			copy_field(&point[0][ii], sizeof(point[0][ii]));
			copy_field(&im_st[0][ii], sizeof(im_st[0][ii]));
		}
		copy_field(&R->interval, sizeof(R->interval));
		copy_field(&R->interval_N, sizeof(R->interval_N));
		copy_field(&R->height, sizeof(R->height));
		copy_field(&R->width, sizeof(R->width));
		copy_field(&R->mem_index_eg, sizeof(unsigned short));
		copy_field(&R->pool_index_eg, sizeof(unsigned short));
		copy_field(&pool_size, sizeof(int));

		// 先写入占位的 size 字段（后续回填）
		const size_t offset_uncompressed_u32 = size_t(hp - header_ptr);
		uint32_t uncompressed_u32 = static_cast<uint32_t>(uncompressed_bytes_total);
		uint32_t compressed_u32 = 0;
		copy_field(&uncompressed_u32, sizeof(uint32_t));
		copy_field(&compressed_u32, sizeof(uint32_t));
		// 断言
		// hp - header_ptr == header_bytes

		// ---------- 先把 header 一次性写入文件 ----------
		if (fwrite(header_ptr, 1, header_bytes, file) != header_bytes)
		{
			fclose(file);
			save_fail = true;

			if (result_list[0] != nullptr) { delete result_list[0]; result_list[0] = nullptr; }
			index_list.erase(index_list.begin());
			save_path_list.erase(save_path_list.begin());
			interval_list.erase(interval_list.begin());
			name_list.erase(name_list.begin());
			result_list.erase(result_list.begin());
			im_st.erase(im_st.begin());
			point.erase(point.begin());
			continue;
		}

		// ---------- zlib 流式压缩（最快等级），按块写入文件 ----------
		z_stream zs;
		memset(&zs, 0, sizeof(zs));
		int zret = deflateInit(&zs, Z_BEST_SPEED);
		if (zret != Z_OK)
		{
			fclose(file);
			save_fail = true;

			if (result_list[0] != nullptr) { delete result_list[0]; result_list[0] = nullptr; }
			index_list.erase(index_list.begin());
			save_path_list.erase(save_path_list.begin());
			interval_list.erase(interval_list.begin());
			name_list.erase(name_list.begin());
			result_list.erase(result_list.begin());
			im_st.erase(im_st.begin());
			point.erase(point.begin());
			continue;
		}

		constexpr size_t OUT_CHUNK = 1u << 15; // 32KB 输出块
		std::unique_ptr<unsigned char[]> outbuf(new unsigned char[OUT_CHUNK]);

		auto deflate_feed = [&](const void* data, size_t len, int flush_flag) -> bool {
			zs.next_in = reinterpret_cast<Bytef*>(const_cast<void*>(data));
			zs.avail_in = static_cast<uInt>(len);

			while (zs.avail_in > 0 || flush_flag == Z_FINISH)
			{
				zs.next_out = outbuf.get();
				zs.avail_out = static_cast<uInt>(OUT_CHUNK);

				int ret = deflate(&zs, (zs.avail_in > 0) ? Z_NO_FLUSH : flush_flag);
				if (ret == Z_STREAM_ERROR) return false;

				size_t have = OUT_CHUNK - zs.avail_out;
				if (have > 0)
				{
					if (fwrite(outbuf.get(), 1, have, file) != have)
						return false;
					compressed_u32 += static_cast<uint32_t>(have);
				}

				if (ret == Z_STREAM_END) break;
				if (zs.avail_in == 0 && flush_flag != Z_FINISH) break;
			}
			return true;
			};

		bool ok = true;
		// 1) pool_mat（连续内存）
		if (ok) ok = deflate_feed(R->pool_mat[0], pool_bytes, 0);
		// 2) mem_mat
		if (ok) ok = deflate_feed(R->mem_mat[0], mem_bytes, 0);
		// 3) pm_mat
		if (ok) ok = deflate_feed(R->pm_mat[0], pm_bytes, 0);
		// 4) sim_result（就在 header 后方的区域）
		if (ok) ok = deflate_feed(sim_result, sim_bytes, Z_FINISH);

		int endret = deflateEnd(&zs);
		ok = ok && (endret == Z_OK);

		if (!ok)
		{
			fclose(file);
			save_fail = true;

			if (result_list[0] != nullptr) { delete result_list[0]; result_list[0] = nullptr; }
			index_list.erase(index_list.begin());
			save_path_list.erase(save_path_list.begin());
			interval_list.erase(interval_list.begin());
			name_list.erase(name_list.begin());
			result_list.erase(result_list.begin());
			im_st.erase(im_st.begin());
			point.erase(point.begin());
			continue;
		}

		// ---------- 回填压缩大小（保持 header 内已写的 uncompressed_size 不变） ----------
		if (fseek(file, static_cast<long>(offset_uncompressed_u32 + sizeof(uint32_t)), SEEK_SET) != 0
			|| fwrite(&compressed_u32, sizeof(uint32_t), 1, file) != 1)
		{
			fclose(file);
			save_fail = true;

			if (result_list[0] != nullptr) { delete result_list[0]; result_list[0] = nullptr; }
			index_list.erase(index_list.begin());
			save_path_list.erase(save_path_list.begin());
			interval_list.erase(interval_list.begin());
			name_list.erase(name_list.begin());
			result_list.erase(result_list.begin());
			im_st.erase(im_st.begin());
			point.erase(point.begin());
			continue;
		}

		fclose(file);

		// ---------- 收尾 & 弹出本次任务 ----------
		if (result_list[0] != nullptr) { delete result_list[0]; result_list[0] = nullptr; }
		index_list.erase(index_list.begin());
		save_path_list.erase(save_path_list.begin());
		interval_list.erase(interval_list.begin());
		name_list.erase(name_list.begin());
		result_list.erase(result_list.begin());
		im_st.erase(im_st.begin());
		point.erase(point.begin());
	}
}
void Save_3dThread::get_save_3d_result(QString save_path, int index, std::vector<QString> name, DIC::Image3D_Result* result, int interval,
	std::vector<size_t> points, std::vector<Image_Struct> im_sts)
{
	save_path_list.push_back(save_path);
	index_list.push_back(index);
	name_list.push_back(name);
	result_list.push_back(result);
	interval_list.push_back(interval);
	if (points.size() != View_number)
	{
		size_t def = 0;
		points.resize(View_number, def);
	}
	if(im_sts.size() != View_number)
	{
		Image_Struct def = Image_Struct();
		im_sts.resize(View_number, def);
	}
	point.push_back(points);
	im_st.push_back(im_sts);
}

ImageLoaderThread::ImageLoaderThread(const std::vector<QString> imageList, int read_data_modes, std::vector<size_t> imageList_points, std::vector<Image_Struct> imageList_structs)
	: imageList(imageList), read_data_mode(read_data_modes), imageList_point(imageList_points), imageList_struct(imageList_structs) {
	buffer.resize(LOAD_RING);
	valid_flags.resize(LOAD_RING, false);

	for (int i = 0; i < LOAD_RING; ++i) {
		buffer[i] = std::make_shared<ImageData>();
	}
}
ImageLoaderThread::~ImageLoaderThread() {
	stop();
	wait();
	buffer.clear();
	valid_flags.clear();
}
void ImageLoaderThread::run() {
	while (!stopped && total_loaded < imageList.size()) {
		if (!valid_flags[write_index]) {
			QString path = imageList[total_loaded];
			DIC::Image2D img;
			if (read_data_mode == 1)
			{
				img.load_msdatainfo(std::string(path.toUtf8()));
			}
			else if (read_data_mode == 2)
			{
				size_t path_point = imageList_point[total_loaded];
				Image_Struct path_struct = imageList_struct[total_loaded];
				img.load_msdata(std::string(path.toUtf8()), path_point, path_struct);
			}
			else
			{
				img.load(std::string(path.toUtf8()));
			}

			if (img.load_valid_image) {
				buffer[write_index]->path = path;
				buffer[write_index]->image = img;
				valid_flags[write_index] = true;

				write_index = (write_index + 1) % LOAD_RING;
				++total_loaded;
			}
		}
		else {
			msleep(1); 
		}
	}
}
std::shared_ptr<ImageData> ImageLoaderThread::getCurrentImage() {
	if (stopped || !valid_flags[read_index]) {
		return nullptr;
	}

	return buffer[read_index];
}
void ImageLoaderThread::advance() {
	valid_flags[read_index] = false;
	read_index = (read_index + 1) % LOAD_RING;
}
void ImageLoaderThread::stop() {
	stopped = true;
}

ImageLoaderThread_multiview::ImageLoaderThread_multiview(const std::vector<QString>* imageLists, int view_nums
	, int read_data_modes, std::vector<size_t>* imageList_points, std::vector<Image_Struct>* imageList_structs) : view_num(view_nums), read_data_mode(read_data_modes)
{
	for (int cc = 0; cc < view_num; ++cc)
	{
		imageList[cc] = imageLists[cc];
		if (imageList_points)
		{
			imageList_point[cc] = imageList_points[cc];
		}
		if (imageList_structs)
		{
			imageList_struct[cc] = imageList_structs[cc];
		}
		buffer[cc].resize(LOAD_RING);
		for (int i = 0; i < LOAD_RING; ++i)
		{
			buffer[cc][i] = std::make_shared<ImageData>();
		}
	}
	for (int i = 0; i < LOAD_RING; ++i)
	{
		valid_flags[i].store(false, std::memory_order_relaxed);
	}
}
ImageLoaderThread_multiview::~ImageLoaderThread_multiview() {
	stop();
	wait();
}
void ImageLoaderThread_multiview::run() {
	while (!stopped.load(std::memory_order_acquire)) {
		if (total_loaded.load(std::memory_order_acquire) >= imageList[0].size()) {
			break;
		}

		size_t current_write = write_index.load(std::memory_order_relaxed);

		if (valid_flags[current_write].load(std::memory_order_acquire)) {
			QThread::msleep(1); 
			continue;
		}

		bool all_valid = true;
		for (int cc = 0; cc < view_num; ++cc) {
			QString path = imageList[cc][total_loaded];
			DIC::Image2D img;

			if (read_data_mode == 1)
			{
				img.load_msdatainfo(std::string(path.toUtf8()));
			}
			else if (read_data_mode == 2)
			{
				size_t path_point = imageList_point[cc][total_loaded];
				Image_Struct path_struct = imageList_struct[cc][total_loaded];
				img.load_msdata(std::string(path.toUtf8()), path_point, path_struct);
			}
			else
			{
				img.load(std::string(path.toUtf8()));
			}

			if (img.load_valid_image) {
				buffer[cc][current_write]->path = path;
				buffer[cc][current_write]->image = img;
			}
			else {
				all_valid = false;
				break;
			}
		}

		if (all_valid) {
			valid_flags[current_write].store(true, std::memory_order_release);
			write_index.store((current_write + 1) % LOAD_RING, std::memory_order_release);
			total_loaded.fetch_add(1, std::memory_order_acq_rel);
		}
		else {
			QThread::msleep(1); // 加载失败略作等待
		}
	}
}
std::vector<std::shared_ptr<ImageData>> ImageLoaderThread_multiview::getCurrentImage() {
	size_t current_read = read_index.load(std::memory_order_acquire);

	if (!valid_flags[current_read].load(std::memory_order_acquire)) {
		return {};
	}

	std::vector<std::shared_ptr<ImageData>> current_images;
	for (int cc = 0; cc < view_num; ++cc) {
		current_images.push_back(buffer[cc][current_read]);
	}
	return current_images;
}
void ImageLoaderThread_multiview::advance() {
	size_t current_read = read_index.load(std::memory_order_acquire);

	valid_flags[current_read].store(false, std::memory_order_release);
	read_index.store((current_read + 1) % LOAD_RING, std::memory_order_release);
}
void ImageLoaderThread_multiview::stop() {
	stopped.store(true, std::memory_order_release);
}

ImageLoaderThread_update::ImageLoaderThread_update(const QString& folderPath, const int& read_data_modes, const QStringList& filter, QString& Image_file_lasts)
	: read_data_mode(read_data_modes), folderPath(folderPath), filters(filter), lastLoadedFile(Image_file_lasts) {
	buffer.resize(LOAD_RING);
	for (int i = 0; i < LOAD_RING; ++i) {
		buffer[i] = std::make_shared<ImageData>();
		valid_flags[i].store(false, std::memory_order_relaxed);
	}
}
ImageLoaderThread_update::~ImageLoaderThread_update() {
	stop();
	wait();
	buffer.clear();
}
void ImageLoaderThread_update::stop() {
	stopped.store(true, std::memory_order_relaxed);
}
void ImageLoaderThread_update::run() {
	QDir dir(folderPath);
	dir.setNameFilters(filters);

	while (!stopped.load(std::memory_order_relaxed)) {
		QFileInfoList fileList = dir.entryInfoList(QDir::Files);
		if (fileList.isEmpty()) {
			QThread::msleep(2);
			continue;
		}

		QFileInfo latestFileInfo;
		QDateTime latestTime;

		for (const QFileInfo& fileInfo : fileList) {
			if (fileInfo.lastModified() > latestTime) {
				latestTime = fileInfo.lastModified();
				latestFileInfo = fileInfo;
			}
		}

		QString currentFile = latestFileInfo.filePath();

		if (!currentFile.isEmpty() && currentFile != lastLoadedFile) {
			size_t next_index = write_index.load(std::memory_order_relaxed);

			if (!valid_flags[next_index].load(std::memory_order_acquire)) {
				auto imageData = std::make_shared<ImageData>();
				if (read_data_mode == 1)
				{
					imageData->image.load_msdatainfo(std::string(currentFile.toUtf8()));
				}
				else
				{
					imageData->image.load(std::string(currentFile.toUtf8()));
				}

				if (imageData->image.load_valid_image) {
					buffer[next_index] = imageData;
					valid_flags[next_index].store(true, std::memory_order_release);

					write_index.store((next_index + 1) % LOAD_RING, std::memory_order_relaxed);
					lastLoadedFile = currentFile;
				}
			}
		}

		QThread::msleep(2);
	}
}
std::shared_ptr<ImageData> ImageLoaderThread_update::getCurrentImage() {
	size_t index = read_index.load(std::memory_order_relaxed);

	if (valid_flags[index].load(std::memory_order_acquire)) {
		return buffer[index];
	}

	return nullptr;
}
void ImageLoaderThread_update::advance() {
	size_t index = read_index.load(std::memory_order_relaxed);
	valid_flags[index].store(false, std::memory_order_release);
	read_index.store((index + 1) % LOAD_RING, std::memory_order_relaxed);
}

ImageLoaderThread_update_multiview::ImageLoaderThread_update_multiview(
	const std::vector<QString>& folderPaths_, const int& read_data_modes,
	const QStringList& filters_,
	std::vector<QString>& lastLoadedFiles_,
	int viewNum)
	: folderPaths(folderPaths_), read_data_mode(read_data_modes),
	filters(filters_),
	lastLoadedFiles(lastLoadedFiles_),
	view_num(viewNum)
{
	for (int i = 0; i < view_num; ++i) {
		buffer[i].resize(LOAD_RING);
		for (int j = 0; j < LOAD_RING; ++j) {
			buffer[i][j] = std::make_shared<ImageData>();
		}
	}

	for (int i = 0; i < LOAD_RING; ++i) {
		valid_flags[i].store(false, std::memory_order_relaxed);
	}
}
void ImageLoaderThread_update_multiview::run() {
	while (!stopped.load(std::memory_order_acquire)) {
		QString currentFiles[MAX_DIC_VIEW];
		QFileInfo latestInfos[MAX_DIC_VIEW];
		QDateTime latestTimes[MAX_DIC_VIEW];
		bool all_new = true;

		for (int cam = 0; cam < view_num; ++cam) {
			QDir dir(folderPaths[cam]);
			dir.setNameFilters(filters);
			QFileInfoList fileList = dir.entryInfoList(QDir::Files);

			if (fileList.isEmpty()) {
				all_new = false;
				break;
			}

			for (const QFileInfo& fileInfo : fileList) {
				if (fileInfo.lastModified() > latestTimes[cam]) {
					latestTimes[cam] = fileInfo.lastModified();
					latestInfos[cam] = fileInfo;
				}
			}

			currentFiles[cam] = latestInfos[cam].filePath();

			if (currentFiles[cam].isEmpty() || currentFiles[cam] == lastLoadedFiles[cam]) {
				all_new = false;
				break;
			}
		}

		if (!all_new) {
			QThread::msleep(2);
			continue;
		}

		size_t next_index = write_index.load(std::memory_order_relaxed);

		if (valid_flags[next_index].load(std::memory_order_acquire)) {
			QThread::msleep(2);
			continue;
		}

		bool all_valid = true;

		for (int cam = 0; cam < view_num; ++cam) {
			auto imageData = std::make_shared<ImageData>();
			if (read_data_mode == 1)
			{
				imageData->image.load_msdatainfo(std::string(currentFiles[cam].toStdString()));
			}
			else
			{
				imageData->image.load(currentFiles[cam].toStdString());
			}

			if (!imageData->image.load_valid_image) {
				all_valid = false;
				break;
			}

			imageData->path = currentFiles[cam];
			buffer[cam][next_index] = imageData;
		}

		if (all_valid) {
			for (int cam = 0; cam < view_num; ++cam) {
				lastLoadedFiles[cam] = currentFiles[cam];
			}

			valid_flags[next_index].store(true, std::memory_order_release);
			write_index.store((next_index + 1) % LOAD_RING, std::memory_order_release);
		}

		QThread::msleep(2);
	}
}
std::vector<std::shared_ptr<ImageData>> ImageLoaderThread_update_multiview::getCurrentImage() {
	size_t index = read_index.load(std::memory_order_acquire);

	if (!valid_flags[index].load(std::memory_order_acquire)) {
		return {};
	}

	std::vector<std::shared_ptr<ImageData>> images;
	for (int cam = 0; cam < view_num; ++cam) {
		images.push_back(buffer[cam][index]);
	}
	return images;
}
void ImageLoaderThread_update_multiview::advance() {
	size_t index = read_index.load(std::memory_order_acquire);
	valid_flags[index].store(false, std::memory_order_release);
	read_index.store((index + 1) % LOAD_RING, std::memory_order_release);
}
void ImageLoaderThread_update_multiview::stop() {
	stopped.store(true, std::memory_order_release);
}
ImageLoaderThread_update_multiview::~ImageLoaderThread_update_multiview() {
	stop();
	wait();

	for (int i = 0; i < view_num; ++i) {
		buffer[i].clear();
	}
}

ImageLoaderThread_camera::ImageLoaderThread_camera(int maxview_nows, int load_rings)
	:maxview_now(maxview_nows) {

	load_ring = load_rings;
	load_ring = load_ring < 1 ? 1 : load_ring;
	for (int i = 0; i < maxview_now; ++i) {
		ring_buffers[i].DATA_THREAD = new SLOT_DATA[load_ring];
		for (int j = 0; j < load_ring; ++j) {
			ring_buffers[i].DATA_THREAD[j].valid.store(false);
			ring_buffers[i].DATA_THREAD[j].in_use.store(false);
			ring_buffers[i].DATA_THREAD[j].image = std::make_shared<ImageData>(); 
		}
	}
}
ImageLoaderThread_camera::~ImageLoaderThread_camera() {
	stop();
	wait(); 
	for (int i = 0; i < maxview_now; ++i) {
		if (ring_buffers[i].DATA_THREAD) {
			for (int j = 0; j < load_ring; ++j) {
				ring_buffers[i].DATA_THREAD[j].image.reset();  // 显式释放 shared_ptr 持有的资源
			}
			delete[] ring_buffers[i].DATA_THREAD;
			ring_buffers[i].DATA_THREAD = nullptr;
		}
	}
}
void ImageLoaderThread_camera::stop() {
	stopped = true;
	while (!has_stopped)
		QThread::msleep(10);
}
void ImageLoaderThread_camera::run() {
	while (!stopped) {
		loop_sleep(1);
	}
	has_stopped = true;
}
void ImageLoaderThread_camera::loop_sleep(int msec)
{
	QTime dieTime = QTime::currentTime().addMSecs(msec);

	while (QTime::currentTime() < dieTime) {
		QCoreApplication::processEvents(QEventLoop::AllEvents, 1);
	}
}
void ImageLoaderThread_camera::receive_image_for_cal(int cam_index, long long time, int width, int height, Image_Struct imag_infos, std::shared_ptr<unsigned char> pData) {
	if (stopped || cam_index < 0 || cam_index >= maxview_now) {
		return;
	}
	auto& ring = ring_buffers[cam_index];
	size_t idx = ring.write_index.load(std::memory_order_relaxed);
	SLOT_DATA& slotCC = ring.DATA_THREAD[idx];

	if (slotCC.valid.load(std::memory_order_acquire) && slotCC.in_use.load(std::memory_order_acquire)) {

		fail_cout++;
		return;
	}

	slotCC.image->time = time;
	slotCC.image->image.load(pData, width, height, imag_infos);
	slotCC.valid.store(true, std::memory_order_release);
	slotCC.in_use.store(false, std::memory_order_release);

	ring.write_index.store((idx + 1) % load_ring, std::memory_order_release);
	pass_cout++;

}
std::shared_ptr<ImageData> ImageLoaderThread_camera::getCurrentImage_once(int camera_view) {
	if (stopped || camera_view < 0 || camera_view >= maxview_now)
		return nullptr;

	auto& ring = ring_buffers[camera_view];
	size_t idx = ring.read_index.load(std::memory_order_acquire);
	SLOT_DATA& slotCC = ring.DATA_THREAD[idx];

	if (!slotCC.valid.load(std::memory_order_acquire))
		return nullptr;

	if (!slotCC.image->image.load_valid_image)
	{
		return nullptr;
	}
	slotCC.in_use.store(true, std::memory_order_relaxed);
	return slotCC.image;
	

}
void ImageLoaderThread_camera::advance_once(int camera_view) {

	if (camera_view < 0 || camera_view >= maxview_now)
		return;

	auto& ring = ring_buffers[camera_view];
	size_t idx = ring.read_index.load(std::memory_order_relaxed);
	SLOT_DATA& slotCC = ring.DATA_THREAD[idx];

	if (slotCC.in_use.load(std::memory_order_acquire)) {
		slotCC.valid.store(false, std::memory_order_release);
		slotCC.in_use.store(false, std::memory_order_relaxed);
		ring.read_index.store((idx + 1) % load_ring, std::memory_order_release);
	}
}
std::vector<std::shared_ptr<ImageData>> ImageLoaderThread_camera::getCurrentImage(int camera_view, int max_get_number) {
	std::vector<std::shared_ptr<ImageData>> result;

	if (stopped || camera_view < 0 || camera_view >= maxview_now || max_get_number <= 0)
		return result;

	auto& ring = ring_buffers[camera_view];
	size_t idx = ring.read_index.load(std::memory_order_acquire);
	for (int i = 0; i < max_get_number; ++i) {
		SLOT_DATA& slotCC = ring.DATA_THREAD[idx];

		if (!slotCC.valid.load(std::memory_order_acquire)) {
			break;
		}

		if (!slotCC.image->image.load_valid_image) {
			break;
		}
		slotCC.in_use.store(true, std::memory_order_relaxed);
		result.push_back(slotCC.image);

		// 预取下一个
		idx = (idx + 1) % load_ring;
	}
	return result;
}
void ImageLoaderThread_camera::advance(int camera_view, int step) {
	if (camera_view < 0 || camera_view >= maxview_now || step <= 0)
		return;

	auto& ring = ring_buffers[camera_view];
	size_t idx = ring.read_index.load(std::memory_order_relaxed);

	for (int i = 0; i < step; ++i) {
		SLOT_DATA& slotCC = ring.DATA_THREAD[idx];

		if (!slotCC.in_use.load(std::memory_order_acquire)) {
			// 当前槽未被使用，不能释放
			break;
		}

		slotCC.valid.store(false, std::memory_order_release);
		slotCC.in_use.store(false, std::memory_order_relaxed);

		idx = (idx + 1) % load_ring;
	}

	ring.read_index.store(idx, std::memory_order_release);
}
std::vector<std::vector<std::shared_ptr<ImageData>>> ImageLoaderThread_camera::getCurrentImages_all(int max_get_number) {
	std::vector<std::vector<std::shared_ptr<ImageData>>> result;
	if (stopped || max_get_number <= 0)
		return result;
	result.resize(maxview_now);
	int min_available = max_get_number;
	for (int view = 0; view < maxview_now; ++view) {
		auto& ring = ring_buffers[view];
		size_t idx = ring.read_index.load(std::memory_order_acquire);
		int available = 0;
		for (int i = 0; i < max_get_number; ++i) {
			SLOT_DATA& slotCC = ring.DATA_THREAD[idx];
			if (!slotCC.valid.load(std::memory_order_acquire))
				break;
			if (!slotCC.image->image.load_valid_image) {
				break;
			}
			++available;
			idx = (idx + 1) % load_ring;
		}
		if (available < min_available)
			min_available = available;
	}
	for (int view = 0; view < maxview_now; ++view) {
		auto& ring = ring_buffers[view];
		size_t idx = ring.read_index.load(std::memory_order_acquire);
		std::vector<std::shared_ptr<ImageData>>& images = result[view];
		for (int i = 0; i < min_available; ++i) {
			SLOT_DATA& slotCC = ring.DATA_THREAD[idx];
			slotCC.in_use.store(true, std::memory_order_relaxed);
			images.push_back(slotCC.image);
			idx = (idx + 1) % load_ring;
		}
	}

	return result;
}
void ImageLoaderThread_camera::advance_all(int step) {
	if (step <= 0)
		return;

	for (int view = 0; view < maxview_now; ++view) {
		auto& ring = ring_buffers[view];
		size_t idx = ring.read_index.load(std::memory_order_relaxed);

		for (int i = 0; i < step; ++i) {
			SLOT_DATA& slotCC = ring.DATA_THREAD[idx];

			if (!slotCC.in_use.load(std::memory_order_acquire)) {
				break;
			}

			slotCC.valid.store(false, std::memory_order_release);
			slotCC.in_use.store(false, std::memory_order_relaxed);
			idx = (idx + 1) % load_ring;
		}

		ring.read_index.store(idx, std::memory_order_release);
	}
}
std::vector<std::shared_ptr<ImageData>> ImageLoaderThread_camera::getCurrentImage_all_once() {
	std::vector<std::shared_ptr<ImageData>> result;

	if (stopped)
		return result;

	result.resize(maxview_now, nullptr);
	bool no_data = false;
	for (int view = 0; view < maxview_now; ++view) {
		auto& ring = ring_buffers[view];
		size_t idx = ring.read_index.load(std::memory_order_acquire);
		SLOT_DATA& slotCC = ring.DATA_THREAD[idx];

		if (slotCC.valid.load(std::memory_order_acquire)) {
			if (!slotCC.image->image.load_valid_image) {
				no_data = true;
			}
			else
			{
				result[view] = slotCC.image;
			}
		}
		else
		{
			no_data = true;
		}
	}
	if (no_data)
	{
		result.clear();
	}
	else
	{
		for (int view = 0; view < maxview_now; ++view) {
			auto& ring = ring_buffers[view];
			size_t idx = ring.read_index.load(std::memory_order_acquire);
			SLOT_DATA& slotCC = ring.DATA_THREAD[idx];
			slotCC.in_use.store(true, std::memory_order_relaxed);
		}
	}
	return result;
}
void ImageLoaderThread_camera::advance_all_once() {
	for (int view = 0; view < maxview_now; ++view) {
		auto& ring = ring_buffers[view];
		size_t idx = ring.read_index.load(std::memory_order_relaxed);
		SLOT_DATA& slotCC = ring.DATA_THREAD[idx];

		if (slotCC.in_use.load(std::memory_order_acquire)) {
			slotCC.valid.store(false, std::memory_order_release);
			slotCC.in_use.store(false, std::memory_order_relaxed);
			ring.read_index.store((idx + 1) % load_ring, std::memory_order_release);
		}
	}
}
float ImageLoaderThread_camera::get_rate() {
	long long total = pass_cout + fail_cout;
	if (total == 0) return 0.0f;
	return 100.0f * fail_cout.load() / total;
}
float ImageLoaderThread_camera::get_pressure() {
	// 只对第一个视角计算压力
	auto& ring = ring_buffers[0];
	int count = 0;
	for (int i = 0; i < load_ring; ++i) {
		if (ring.DATA_THREAD[i].valid.load(std::memory_order_relaxed))
			count++;
	}
	return 100.0f * count / load_ring;
}
void ImageLoaderThread_camera::re_set_rate() {
	fail_cout = 0;
	pass_cout = 0;
}

DIC_Qrealtime_2d::DIC_Qrealtime_2d(QString save_paths, int data_read_modes, int cal_modes, int cocurrent_numbers, bool need_saves)
{
	qRegisterMetaType<DIC::Image2D_Result>("DIC::Image2D_Result");
	qRegisterMetaType<DIC::Image3D_Result>("DIC::Image3D_Result");
	qRegisterMetaType<cv::Mat>("cv::Mat");
	qRegisterMetaType<std::vector<cv::Mat>>("std::vector<cv::Mat>");
	qRegisterMetaType<std::shared_ptr<unsigned char>>("std::shared_ptr<unsigned char>");
	qRegisterMetaType<std::vector<std::vector<Point_2D_struct_d>>>("std::vector<std::vector<Point_2D_struct_d>>");
	qRegisterMetaType<std::vector<std::vector<Point_2D_struct_line>>>("std::vector<std::vector<Point_2D_struct_line>>");
	qRegisterMetaType<std::vector<std::vector<std::vector<Point_2D_struct_line_all>>>>("std::vector<std::vector<std::vector<Point_2D_struct_line_all>>>");
	qRegisterMetaType<std::vector<std::vector<Point_3D_struct_d>>>("std::vector<std::vector<Point_3D_struct_d>>");
	qRegisterMetaType<std::vector<std::vector<Point_3D_struct_line>>>("std::vector<std::vector<Point_3D_struct_line>>");
	qRegisterMetaType<std::vector<std::vector<std::vector<Point_3D_struct_line_all>>>>("std::vector<std::vector<std::vector<Point_3D_struct_line_all>>>");
	cal_mode = cal_modes;
	data_read_mode = data_read_modes;
	need_save = need_saves;
	save_path = save_paths;
	cocurrent_number = cocurrent_numbers;
}
DIC_Qrealtime_2d::~DIC_Qrealtime_2d()
{
	if (result_ref != NULL)
	{
		delete result_ref;
		result_ref = NULL;
	}
}
void DIC_Qrealtime_2d::copybefore_result(DIC::Image2D_Result* Before_mat, DIC::Image2D_Result* now_mat)
{
	size_t rows = Ref_image->eg_mat.rows();
	size_t cols = Ref_image->eg_mat.cols();
	size_t total = rows * cols;

	tbb::parallel_for(size_t(0), total, [&](size_t idx) {
		size_t ii = idx / cols; // 行索引
		size_t jj = idx % cols; // 列索引

		if (Before_mat->at_result_valid(ii, jj) && Before_mat->at_result(ii, jj).valid)
		{
			auto& before = Before_mat->at_result(ii, jj);
			auto& now = now_mat->at_result_befero(ii, jj);
			now.Displace_pixel.x = before.Displace_pixel.x;
			now.Displace_pixel.y = before.Displace_pixel.y;
			now.dudp1 = before.dudp1;
			now.dudp2 = before.dudp2;
			now.dvdp1 = before.dvdp1;
			now.dvdp2 = before.dvdp2;
			now.valid = true;
		}
		});
}
void DIC_Qrealtime_2d::run()
{
	int cpu_thread_number = omp_get_num_procs();
	omp_set_num_threads(cpu_thread_number - Thread_for_show);
	std::vector<int> point_index;
	point_index.resize(point_cal.size());
	std::vector<std::array<int, 2>> linet_index;
	linet_index.resize(line_cal.size());

	size_t time_zero = -1;

	cv::Mat last_image;
	std::vector<std::vector<Point_2D_struct_d>> Cal_for_point;
	Cal_for_point.resize(point_cal.size());
	std::vector<Point_2D_struct> ref_result;
	ref_result.resize(point_cal.size());
	std::vector<bool> exist_result;
	exist_result.resize(point_cal.size());
	for (int cs = 0; cs < exist_result.size(); cs++)
	{
		exist_result[cs] = false;
	}
	std::vector<std::vector<Point_2D_struct_line>> Cal_for_line;
	Cal_for_line.resize(line_cal.size());
	std::vector<Point_2D_struct_line> ref_result_line;
	ref_result_line.resize(line_cal.size());
	std::vector<double> ref_result_line_theta;
	ref_result_line_theta.resize(line_cal.size());
	std::vector<double> ref_result_line_theta_d;
	ref_result_line_theta_d.resize(line_cal.size());
	std::vector<bool> exist_result_line;
	exist_result_line.resize(line_cal.size());
	for (int cs = 0; cs < exist_result_line.size(); cs++)
	{
		exist_result_line[cs] = false;
	}

	std::vector<std::vector<std::vector<Point_2D_struct_line_all>>> Cal_for_line_all;
	Cal_for_line_all.resize(line_all_cal.size());
	std::vector<std::vector<Point_2D_struct_line_all>> ref_result_line_all;
	ref_result_line_all.resize(line_all_cal.size());
	std::vector<bool> exist_result_line_all;
	exist_result_line_all.resize(line_all_cal.size());
	for (int cs = 0; cs < exist_result_line_all.size(); cs++)
	{
		exist_result_line_all[cs] = false;
	}

	for (int ii = 0; ii < point_cal.size(); ii++)
	{
		int index = -1;
		for (int jj = 0; jj < sind_points_for_Cal.size(); jj++)
		{
			if (point_cal[ii].x == sind_points_for_Cal[jj].pos.x && point_cal[ii].y == sind_points_for_Cal[jj].pos.y)
			{
				index = jj;
				break;
			}
		}
		point_index[ii] = index;
	}
	for (int ii = 0; ii < line_cal.size(); ii++)
	{
		for (int ps = 0; ps < 2; ps++)
		{
			int index = -1;
			for (int jj = 0; jj < sind_points_for_Cal.size(); jj++)
			{
				if (line_cal[ii].x[ps] == sind_points_for_Cal[jj].pos.x && line_cal[ii].y[ps] == sind_points_for_Cal[jj].pos.y)
				{
					index = jj;
					break;
				}
			}
			linet_index[ii][ps] = index;
		}
	}
	long long s1;
	bool has_used_s1 = true;
	switch (cal_mode)
	{
	case 0:
	{
		auto time_all_begin = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
		long long time_all_now_bf = time_all_begin;

		float e1_time_curr = 0;
		float e2_time_curr = 0;
		float e3_time_curr = 0;
		float icgn_time_curr = 0;
		int points_inline_curr = 0;

		float e1_time_curr_all = 0;
		float e2_time_curr_all = 0;
		float e3_time_curr_all = 0;
		float icgn_time_curr_all = 0;
		int points_inline_curr_all = 0;
		float speed_curr = 0;
		int cur_index = 1;
		int cal_number = 0;
		ImageLoaderThread* loader = new ImageLoaderThread(Image_file_serial, data_read_mode, Image_file_serial_point, Image_file_serial_struct);
		loader->start();

		while (1)
		{
			auto imgData = loader->getCurrentImage();
			if (imgData)
			{
				break;
			}
		}
		loader->advance();
		Save_2dThread* saver = new Save_2dThread(data_read_mode);
		saver->start();

		for (cur_index = 1; cur_index < Image_file_serial.size(); cur_index++)
		{
			if (need_stop)
			{
				loader->stop();
				break;
			}
			if (has_used_s1)
			{
				s1 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
				has_used_s1 = false;
			}
			auto imgData = loader->getCurrentImage();
			if (!imgData)
			{
				cur_index--;
				continue;
			}
			cur_I = &imgData->image;
			if (!cur_I->load_valid_image)
			{
				continue;
			}
			if (cur_index == 1)
			{
				time_zero = imgData->image.imag_info.camera_time;
			}
			float time_de = cur_index + 1;
			if (time_zero != -1 && imgData->image.imag_info.real_time)
			{
				time_de = (float)(imgData->image.imag_info.camera_time - time_zero) / 100000000.0;
			}
			cur_I->copy_fftwplan(Ref_image);
			has_used_s1 = true;
			if (!need_save)
			{
				delete result_now;
				result_now = NULL;
			}
			result_now = new DIC::Image2D_Result(Ref_image->eg_mat.cols(), Ref_image->eg_mat.rows());
			result_now->alloc_mem_result_and_before_vec(alloc_map);
			copybefore_result(result_ref, result_now);

			long long time_echo = 0;
			long long time_cos = 0;
			bool has_cal = false;
			Camera_params cam_p = Camera_params();
			if (Calibration_number != 0)
			{
				has_cal = true;
				cam_p = Calibration_params[0];
			}
			auto e1 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s1;
			auto s2 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
			DIC::DIC_algorithm::calculation_2D_global(Ref_image,
				cur_I,
				sind_points_for_Cal,
				result_now,
				Parm_for_Cal,
				line_all_cal.size() != 0,
				&time_echo,
				&time_cos,
				has_cal,
				cam_p);
			last_image = cur_I->cv_mat;
			long long time_all_now = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
			auto e2 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s2;
			auto s3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();

			result_ref->quick_copy(*result_now);
			if (need_save)
			{
				while (saver->index_list.size() != 0)
				{
					msleep(1);
				}
				if (!imgData->image.imag_info.real_time)
				{
					cur_I->imag_info.system_time = time_de;
				}
				else
				{
					cur_I->imag_info.system_time = imgData->image.imag_info.system_time;
					cur_I->imag_info.camera_time = imgData->image.imag_info.camera_time;
				}
				saver->get_save_2d_result(save_path, cur_index, QString::fromUtf8(cur_I->file_path), result_now, Parm_for_Cal.interval
					, cur_I->ms_point, cur_I->imag_info);
			}


			for (int cs = 0; cs < point_cal.size(); cs++)
			{
				if (!exist_result[cs] && result_now->at_result_valid(point_cal[cs].x, point_cal[cs].y) && result_now->at_result(point_cal[cs].x, point_cal[cs].y).valid)
				{
					ref_result[cs] = result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_pixel;
					exist_result[cs] = true;
				}
				if (result_now->at_result(point_cal[cs].x, point_cal[cs].y).valid)
				{
					Cal_for_point[cs].push_back(Point_2D_struct_d(result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_pixel.x
						, result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_pixel.y
						, result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_pixel.x - ref_result[cs].x
						, result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_pixel.y - ref_result[cs].y,
						sqrt((result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_pixel.x - ref_result[cs].x) * (result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_pixel.x - ref_result[cs].x)
							+ (result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_pixel.y - ref_result[cs].y) * (result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_pixel.y - ref_result[cs].y))
						, -time_de));
				}
				else
				{
					Cal_for_point[cs].push_back(Point_2D_struct_d());
				}

			}

			for (int cs = 0; cs < line_cal.size(); cs++)
			{
				if (!exist_result_line[cs]
					&& result_now->at_result_valid(line_cal[cs].x[0], line_cal[cs].y[0]) && result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).valid
					&& result_now->at_result_valid(line_cal[cs].x[1], line_cal[cs].y[1]) 
					&& result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).valid)
				{
					double dx = result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).Cur_pixel.x - result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).Cur_pixel.x;
					double dy = result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).Cur_pixel.y - result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).Cur_pixel.y;

					double theta = -atan2(dx, dy) / M_PI * 180.0;
					double length = sqrt(dx * dx + dy * dy);

					ref_result_line[cs].l = length;
					ref_result_line[cs].theta = theta;

					exist_result_line[cs] = true;
					ref_result_line_theta[cs] = theta;
					ref_result_line_theta_d[cs] = 0;
				}
				std::vector<float> x_for_re_vec;
				std::vector<float> y_for_re_vec;
				float l_for_re_vec;
				float dl_for_re_vec;
				float theta_for_re_vec;
				float dtheta_for_re_vec;
				for (int ps = 0; ps < 2; ps++)
				{
					if (result_now->at_result_valid(line_cal[cs].x[ps], line_cal[cs].y[ps]) && result_now->at_result(line_cal[cs].x[ps], line_cal[cs].y[ps]).valid)
					{
						x_for_re_vec.push_back(result_now->at_result(line_cal[cs].x[ps], line_cal[cs].y[ps]).Cur_pixel.x);
						y_for_re_vec.push_back(result_now->at_result(line_cal[cs].x[ps], line_cal[cs].y[ps]).Cur_pixel.y);
					}
					else
					{
						x_for_re_vec.push_back(NAN);
						y_for_re_vec.push_back(NAN);
					}
				}
				if (result_now->at_result_valid(line_cal[cs].x[0], line_cal[cs].y[0]) && result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).valid
					&& result_now->at_result_valid(line_cal[cs].x[1], line_cal[cs].y[1])
					&& result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).valid)
				{
					double dx = result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).Cur_pixel.x - result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).Cur_pixel.x;
					double dy = result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).Cur_pixel.y - result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).Cur_pixel.y;

					double l_npw = sqrt(dx * dx + dy * dy);
					double cur_theta = -atan2(dx, dy) / M_PI * 180.0;
					double dtheta = cur_theta - ref_result_line_theta[cs];
					while (dtheta > 180) dtheta -= 360;
					while (dtheta < -180) dtheta += 360;
					dtheta += ref_result_line_theta_d[cs];
					ref_result_line_theta[cs] = cur_theta;
					ref_result_line_theta_d[cs] = dtheta;
					l_for_re_vec = l_npw;
					dl_for_re_vec = (l_npw - ref_result_line[cs].l) / ref_result_line[cs].l;
					theta_for_re_vec = ref_result_line[cs].theta + dtheta;
					dtheta_for_re_vec = dtheta;
				}
				else
				{
					l_for_re_vec = NAN;
					dl_for_re_vec = NAN;
					theta_for_re_vec = NAN;
					dtheta_for_re_vec = NAN;
				}
				Cal_for_line[cs].push_back(Point_2D_struct_line(x_for_re_vec, y_for_re_vec, l_for_re_vec, theta_for_re_vec
					, dl_for_re_vec, dtheta_for_re_vec, -time_de));
			}
			for (int cs = 0; cs < line_all_cal.size(); cs++)
			{
				Cal_for_line_all[cs].push_back({});
				Cal_for_line_all[cs].back().resize(line_all_cal[cs].size());
				for (int ps = 0; ps < line_all_cal[cs].size(); ps++)
				{
					if (result_now->at_result_valid(line_all_cal[cs][ps].x[0], line_all_cal[cs][ps].y[0]) && result_now->at_result(line_all_cal[cs][ps].x[0], line_all_cal[cs][ps].y[0]).valid
						&& result_now->at_result_valid(line_all_cal[cs][ps].x[1], line_all_cal[cs][ps].y[1]) && result_now->at_result(line_all_cal[cs][ps].x[1], line_all_cal[cs][ps].y[1]).valid
						&& result_now->at_result_valid(line_all_cal[cs][ps].x[2], line_all_cal[cs][ps].y[2]) && result_now->at_result(line_all_cal[cs][ps].x[2], line_all_cal[cs][ps].y[2]).valid
						&& result_now->at_result_valid(line_all_cal[cs][ps].x[3], line_all_cal[cs][ps].y[3]) && result_now->at_result(line_all_cal[cs][ps].x[3], line_all_cal[cs][ps].y[3]).valid)
					{
						float dxcc = NAN, dycc = NAN, dtcc = NAN;
						float xcc = result_now->at_result(line_all_cal[cs][ps].x[0], line_all_cal[cs][ps].y[0]).Cur_pixel.x * line_all_cal[cs][ps].coff[0]
							+ result_now->at_result(line_all_cal[cs][ps].x[1], line_all_cal[cs][ps].y[1]).Cur_pixel.x * line_all_cal[cs][ps].coff[1]
							+ result_now->at_result(line_all_cal[cs][ps].x[2], line_all_cal[cs][ps].y[2]).Cur_pixel.x * line_all_cal[cs][ps].coff[2]
							+ result_now->at_result(line_all_cal[cs][ps].x[3], line_all_cal[cs][ps].y[3]).Cur_pixel.x * line_all_cal[cs][ps].coff[3];
						float ycc = result_now->at_result(line_all_cal[cs][ps].x[0], line_all_cal[cs][ps].y[0]).Cur_pixel.y * line_all_cal[cs][ps].coff[0]
							+ result_now->at_result(line_all_cal[cs][ps].x[1], line_all_cal[cs][ps].y[1]).Cur_pixel.y * line_all_cal[cs][ps].coff[1]
							+ result_now->at_result(line_all_cal[cs][ps].x[2], line_all_cal[cs][ps].y[2]).Cur_pixel.y * line_all_cal[cs][ps].coff[2]
							+ result_now->at_result(line_all_cal[cs][ps].x[3], line_all_cal[cs][ps].y[3]).Cur_pixel.y * line_all_cal[cs][ps].coff[3];
						if (exist_result_line_all[cs] && !isnan(ref_result_line_all[cs][ps].x) && !isnan(ref_result_line_all[cs][ps].y))
						{
							dxcc = xcc - ref_result_line_all[cs][ps].x;
							dycc = ycc - ref_result_line_all[cs][ps].y;
							dtcc = sqrt(dxcc * dxcc + dycc * dycc);
						}
						else
						{
							dxcc = 0;
							dycc = 0;
							dtcc = 0;
						}
						Cal_for_line_all[cs].back()[ps] = (Point_2D_struct_line_all(xcc, ycc, dxcc, dycc, dtcc, line_all_cal[cs][ps].l, -time_de));
					}
					else
					{
						Cal_for_line_all[cs].back()[ps] = (Point_2D_struct_line_all(NAN, NAN, NAN, NAN, NAN, line_all_cal[cs][ps].l, -time_de));
					}
				}
				if (!exist_result_line_all[cs])
				{
					ref_result_line_all[cs] = Cal_for_line_all[cs].back();
					exist_result_line_all[cs] = true;
				}
			}
			auto e3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s3;
			speed_curr = ((float)(result_now->valid_points)) / (((float)(e1 + e2 + e3)) / 1000.0 / 1000.0) / 1000.0;
			e1_time_curr = e1;
			e2_time_curr = e2;
			e3_time_curr = e3;
			e1_time_curr_all += e1_time_curr;
			e2_time_curr_all += e2_time_curr;
			points_inline_curr = (result_now->valid_points);
			points_inline_curr_all += points_inline_curr;
			icgn_time_curr = time_cos;
			icgn_time_curr_all += icgn_time_curr;
			if ((time_all_now - time_all_now_bf) > 200 * 1000)
			{
				QString time_label;
				time_all_now_bf = time_all_now;
				long long diff = time_all_now - time_all_begin; // 时间差（毫秒）
				long long seconds = diff / 1000000; // 转换为秒

				long long hours = seconds / 3600;
				long long minutes = (seconds % 3600) / 60;
				long long secs = seconds % 60;

				if (hours > 0) {
					time_label = QString("%1h:%2m:%3s").arg(hours).arg(minutes, 2, 10, QChar('0')).arg(secs, 2, 10, QChar('0'));
				}
				else if (minutes > 0) {
					time_label = QString("%1m:%2s").arg(minutes).arg(secs, 2, 10, QChar('0'));
				}
				else {
					time_label = QString("%1s").arg(secs);
				}
				emit send_using_time(time_label);
				if (speed_curr > 1)
				{
					emit send_speed(QString::number(speed_curr, 'f', 1) + "Kpoi/second");
				}
				else
				{
					emit send_speed(QString::number(speed_curr * 1000, 'f', 1) + "poi/second");
				}
				e3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s3;
				e3_time_curr = e3;
				
				emit send_speed_inf(tr("Points Count:") + QString::number(points_inline_curr) + "\n"
					+ tr("Pre-Process(load data):") + QString::number((float)e1_time_curr / 1000, 'f', 2) + "ms\n"
					+ tr("All-Cal(Interp/Search/ICGN/Copy):") + QString::number((float)e2_time_curr / 1000, 'f', 2) + "ms\n"
					+ tr(":INCLUDING-ICGN:") + QString::number(icgn_time_curr) + "ms\n"
					+ tr("Save:") + QString::number((float)e3_time_curr / 1000, 'f', 2) + "ms");
				emit send_current_result(cur_index, *result_ref, Cal_for_line_all, last_image);
				emit send_current_points_result(Cal_for_point, Cal_for_line, last_image);
				for (int cs = 0; cs < Cal_for_point.size(); cs++)
				{
					Cal_for_point[cs].clear();
				}
				for (int cs = 0; cs < Cal_for_line.size(); cs++)
				{
					Cal_for_line[cs].clear();
				}
				for (int cs = 0; cs < Cal_for_line_all.size(); cs++)
				{
					Cal_for_line_all[cs].clear();
				}
			}
			e3_time_curr_all += e3_time_curr;
			cal_number++;
			loader->advance();
		}
		long long time_all_now = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
		QString time_label;
		time_all_now_bf = time_all_now;
		long long diff = time_all_now - time_all_begin; // 时间差（毫秒）
		long long seconds = diff / 1000000; // 转换为秒

		long long hours = seconds / 3600;
		long long minutes = (seconds % 3600) / 60;
		long long secs = seconds % 60;

		if (hours > 0) {
			time_label = QString("%1h:%2m:%3s").arg(hours).arg(minutes, 2, 10, QChar('0')).arg(secs, 2, 10, QChar('0'));
		}
		else if (minutes > 0) {
			time_label = QString("%1m:%2s").arg(minutes).arg(secs, 2, 10, QChar('0'));
		}
		else {
			time_label = QString("%1s").arg(secs);
		}
		speed_curr = (points_inline_curr_all) / (((float)(e1_time_curr_all + e2_time_curr_all + e3_time_curr_all)) / 1000.0 / 1000.0) / 1000.0;
		if (speed_curr > 1)
		{
			emit send_speed(QString::number(speed_curr, 'f', 1) + "Kpoi/second");
		}
		else
		{
			emit send_speed(QString::number(speed_curr * 1000, 'f', 1) + "poi/second");
		}
		emit send_using_time(time_label);
		points_inline_curr_all = (float)points_inline_curr_all / (float)cal_number;
		emit send_speed_inf(tr("Points Count:") + QString::number(points_inline_curr) + "\n"
			+ tr("Pre-Process(load data):") + QString::number((float)e1_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms\n"
			+ tr("All-Cal(Interp/Search/ICGN/Copy):") + QString::number((float)e2_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms\n"
			+ tr(":INCLUDING-ICGN:") + QString::number((float)icgn_time_curr_all / (float)cal_number, 'f', 1) + "ms\n"
			+ tr("Save:") + QString::number((float)e3_time_curr_all / (float)cal_number / 1000,'f',1) + "ms");
		emit send_current_points_result(Cal_for_point, Cal_for_line, last_image);
		emit send_current_result(cur_index - 1, *result_ref, Cal_for_line_all, last_image);
		for (int cs = 0; cs < Cal_for_point.size(); cs++)
		{
			Cal_for_point[cs].clear();
		}
		for (int cs = 0; cs < Cal_for_line.size(); cs++)
		{
			Cal_for_line[cs].clear();
		}
		for (int cs = 0; cs < Cal_for_line_all.size(); cs++)
		{
			Cal_for_line_all[cs].clear();
		}
		saver->need_stop = true;
		while (saver->isRunning())
		{
			msleep(1);
		}
		delete saver;
		loader->stop();
		while (loader->isRunning())
		{
			msleep(2);
		}
		delete loader;
	}
	break;
	case 1:
	{
		auto time_all_begin = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
		long long time_all_now_bf = time_all_begin;

		float e1_time_curr = 0;
		float e2_time_curr = 0;
		float e3_time_curr = 0;
		float icgn_time_curr = 0;
		int points_inline_curr = 0;

		float e1_time_curr_all = 0;
		float e2_time_curr_all = 0;
		float e3_time_curr_all = 0;
		float icgn_time_curr_all = 0;
		int points_inline_curr_all = 0;
		float speed_curr = 0;
		int cal_number = 0;
		ImageLoaderThread_update* loader = new ImageLoaderThread_update(Image_file, data_read_mode, filters, Image_file_last);
		loader->start();
		Save_2dThread* saver = new Save_2dThread(data_read_mode);
		saver->start();

		while(1)
		{
			if (need_stop)
			{
				loader->stop();
				break;
			}
			if (has_used_s1)
			{
				s1 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
				has_used_s1 = false;
			}
			auto imgData = loader->getCurrentImage();
			if (!imgData)
			{
				continue;
			}
			cur_I = &imgData->image;
			if (!cur_I->load_valid_image)
			{
				continue;
			}
			if (cal_number == 0)
			{
				time_zero = imgData->image.imag_info.camera_time;
			}
			float time_de = cal_number + 1;
			if (time_zero != -1 && imgData->image.imag_info.real_time)
			{
				time_de = (float)(imgData->image.imag_info.camera_time - time_zero) / 100000000.0;
			}
			cur_I->copy_fftwplan(Ref_image);
			has_used_s1 = true;
			if (!need_save)
			{
				delete result_now;
				result_now = NULL;
			}
			result_now = new DIC::Image2D_Result(Ref_image->eg_mat.cols(), Ref_image->eg_mat.rows());
			result_now->alloc_mem_result_and_before_vec(alloc_map);
			copybefore_result(result_ref, result_now);

			long long time_echo = 0;
			long long time_cos = 0;
			bool has_cal = false;
			Camera_params cam_p = Camera_params();
			if (Calibration_number != 0)
			{
				has_cal = true;
				cam_p = Calibration_params[0];
			}
			auto e1 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s1;
			auto s2 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
			DIC::DIC_algorithm::calculation_2D_global(Ref_image,
				cur_I,
				sind_points_for_Cal,
				result_now,
				Parm_for_Cal,
				line_all_cal.size() != 0,
				&time_echo,
				&time_cos,
				has_cal,
				cam_p);
			last_image = cur_I->cv_mat;
			long long time_all_now = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
			auto e2 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s2;
			auto s3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();

			result_ref->quick_copy(*result_now);
			if (need_save)
			{
				while (saver->index_list.size() != 0)
				{
					msleep(1);
				}
				if (!imgData->image.imag_info.real_time)
				{
					cur_I->imag_info.system_time = time_de;
				}
				else
				{
					cur_I->imag_info.system_time = imgData->image.imag_info.system_time;
					cur_I->imag_info.camera_time = imgData->image.imag_info.camera_time;
				}
				saver->get_save_2d_result(save_path, cal_number, QString::fromUtf8(cur_I->file_path), result_now, Parm_for_Cal.interval, cur_I->ms_point, cur_I->imag_info);
			}

			for (int cs = 0; cs < point_cal.size(); cs++)
			{
				if (!exist_result[cs] && result_now->at_result_valid(point_cal[cs].x, point_cal[cs].y) && result_now->at_result(point_cal[cs].x, point_cal[cs].y).valid)
				{
					ref_result[cs] = result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_pixel;
					exist_result[cs] = true;
				}
				if (result_now->at_result(point_cal[cs].x, point_cal[cs].y).valid)
				{
					Cal_for_point[cs].push_back(Point_2D_struct_d(result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_pixel.x
						, result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_pixel.y
						, result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_pixel.x - ref_result[cs].x
						, result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_pixel.y - ref_result[cs].y,
						sqrt((result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_pixel.x - ref_result[cs].x) * (result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_pixel.x - ref_result[cs].x)
							+ (result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_pixel.y - ref_result[cs].y) * (result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_pixel.y - ref_result[cs].y))
						, -time_de));
				}
				else
				{
					Cal_for_point[cs].push_back(Point_2D_struct_d());
				}

			}

			for (int cs = 0; cs < line_cal.size(); cs++)
			{
				if (!exist_result_line[cs]
					&& result_now->at_result_valid(line_cal[cs].x[0], line_cal[cs].y[0]) && result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).valid
					&& result_now->at_result_valid(line_cal[cs].x[1], line_cal[cs].y[1])
					&& result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).valid)
				{
					double dx = result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).Cur_pixel.x - result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).Cur_pixel.x;
					double dy = result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).Cur_pixel.y - result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).Cur_pixel.y;

					double theta = -atan2(dx, dy) / M_PI * 180.0;
					double length = sqrt(dx * dx + dy * dy);

					ref_result_line[cs].l = length;
					ref_result_line[cs].theta = theta;

					exist_result_line[cs] = true;
					ref_result_line_theta[cs] = theta;
					ref_result_line_theta_d[cs] = 0;
				}
				std::vector<float> x_for_re_vec;
				std::vector<float> y_for_re_vec;
				float l_for_re_vec;
				float dl_for_re_vec;
				float theta_for_re_vec;
				float dtheta_for_re_vec;
				for (int ps = 0; ps < 2; ps++)
				{
					if (result_now->at_result_valid(line_cal[cs].x[ps], line_cal[cs].y[ps]) && result_now->at_result(line_cal[cs].x[ps], line_cal[cs].y[ps]).valid)
					{
						x_for_re_vec.push_back(result_now->at_result(line_cal[cs].x[ps], line_cal[cs].y[ps]).Cur_pixel.x);
						y_for_re_vec.push_back(result_now->at_result(line_cal[cs].x[ps], line_cal[cs].y[ps]).Cur_pixel.y);
					}
					else
					{
						x_for_re_vec.push_back(NAN);
						y_for_re_vec.push_back(NAN);
					}
				}
				if (result_now->at_result_valid(line_cal[cs].x[0], line_cal[cs].y[0]) && result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).valid
					&& result_now->at_result_valid(line_cal[cs].x[1], line_cal[cs].y[1])
					&& result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).valid)
				{
					double dx = result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).Cur_pixel.x - result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).Cur_pixel.x;
					double dy = result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).Cur_pixel.y - result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).Cur_pixel.y;
					double l_npw = sqrt(dx * dx + dy * dy);
					double cur_theta = -atan2(dx, dy) / M_PI * 180.0;
					double dtheta = cur_theta - ref_result_line_theta[cs];
					while (dtheta > 180) dtheta -= 360;
					while (dtheta < -180) dtheta += 360;
					dtheta += ref_result_line_theta_d[cs];
					ref_result_line_theta[cs] = cur_theta;
					ref_result_line_theta_d[cs] = dtheta;
					l_for_re_vec = l_npw;
					dl_for_re_vec = (l_npw - ref_result_line[cs].l) / ref_result_line[cs].l;
					theta_for_re_vec = ref_result_line[cs].theta + dtheta;
					dtheta_for_re_vec = dtheta;
				}
				else
				{
					l_for_re_vec = NAN;
					dl_for_re_vec = NAN;
					theta_for_re_vec = NAN;
					dtheta_for_re_vec = NAN;
				}
				Cal_for_line[cs].push_back(Point_2D_struct_line(x_for_re_vec, y_for_re_vec, l_for_re_vec
					, theta_for_re_vec, dl_for_re_vec, dtheta_for_re_vec, -time_de));
			}

			for (int cs = 0; cs < line_all_cal.size(); cs++)
			{
				Cal_for_line_all[cs].push_back({});
				Cal_for_line_all[cs].back().resize(line_all_cal[cs].size());
				for (int ps = 0; ps < line_all_cal[cs].size(); ps++)
				{
					if (result_now->at_result_valid(line_all_cal[cs][ps].x[0], line_all_cal[cs][ps].y[0]) && result_now->at_result(line_all_cal[cs][ps].x[0], line_all_cal[cs][ps].y[0]).valid
						&& result_now->at_result_valid(line_all_cal[cs][ps].x[1], line_all_cal[cs][ps].y[1]) && result_now->at_result(line_all_cal[cs][ps].x[1], line_all_cal[cs][ps].y[1]).valid
						&& result_now->at_result_valid(line_all_cal[cs][ps].x[2], line_all_cal[cs][ps].y[2]) && result_now->at_result(line_all_cal[cs][ps].x[2], line_all_cal[cs][ps].y[2]).valid
						&& result_now->at_result_valid(line_all_cal[cs][ps].x[3], line_all_cal[cs][ps].y[3]) && result_now->at_result(line_all_cal[cs][ps].x[3], line_all_cal[cs][ps].y[3]).valid)
					{
						float dxcc = NAN, dycc = NAN, dtcc = NAN;
						float xcc = result_now->at_result(line_all_cal[cs][ps].x[0], line_all_cal[cs][ps].y[0]).Cur_pixel.x * line_all_cal[cs][ps].coff[0]
							+ result_now->at_result(line_all_cal[cs][ps].x[1], line_all_cal[cs][ps].y[1]).Cur_pixel.x * line_all_cal[cs][ps].coff[1]
							+ result_now->at_result(line_all_cal[cs][ps].x[2], line_all_cal[cs][ps].y[2]).Cur_pixel.x * line_all_cal[cs][ps].coff[2]
							+ result_now->at_result(line_all_cal[cs][ps].x[3], line_all_cal[cs][ps].y[3]).Cur_pixel.x * line_all_cal[cs][ps].coff[3];
						float ycc = result_now->at_result(line_all_cal[cs][ps].x[0], line_all_cal[cs][ps].y[0]).Cur_pixel.y * line_all_cal[cs][ps].coff[0]
							+ result_now->at_result(line_all_cal[cs][ps].x[1], line_all_cal[cs][ps].y[1]).Cur_pixel.y * line_all_cal[cs][ps].coff[1]
							+ result_now->at_result(line_all_cal[cs][ps].x[2], line_all_cal[cs][ps].y[2]).Cur_pixel.y * line_all_cal[cs][ps].coff[2]
							+ result_now->at_result(line_all_cal[cs][ps].x[3], line_all_cal[cs][ps].y[3]).Cur_pixel.y * line_all_cal[cs][ps].coff[3];
						if (exist_result_line_all[cs] && !isnan(ref_result_line_all[cs][ps].x) && !isnan(ref_result_line_all[cs][ps].y))
						{
							dxcc = xcc - ref_result_line_all[cs][ps].x;
							dycc = ycc - ref_result_line_all[cs][ps].y;
							dtcc = sqrt(dxcc * dxcc + dycc * dycc);
						}
						else
						{
							dxcc = 0;
							dycc = 0;
							dtcc = 0;
						}
						Cal_for_line_all[cs].back()[ps] = (Point_2D_struct_line_all(xcc, ycc, dxcc, dycc, dtcc, line_all_cal[cs][ps].l, -time_de));
					}
					else
					{
						Cal_for_line_all[cs].back()[ps] = (Point_2D_struct_line_all(NAN, NAN, NAN, NAN, NAN, line_all_cal[cs][ps].l, -time_de));
					}
				}
				if (!exist_result_line_all[cs])
				{
					ref_result_line_all[cs] = Cal_for_line_all[cs].back();
					exist_result_line_all[cs] = true;
				}
			}
			auto e3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s3;
			speed_curr = ((float)(result_now->valid_points)) / (((float)(e1 + e2 + e3)) / 1000.0 / 1000.0) / 1000.0;
			e1_time_curr = e1;
			e2_time_curr = e2;
			e3_time_curr = e3;
			e1_time_curr_all += e1_time_curr;
			e2_time_curr_all += e2_time_curr;
			points_inline_curr = (result_now->valid_points);
			points_inline_curr_all += points_inline_curr;
			icgn_time_curr = time_cos;
			icgn_time_curr_all += icgn_time_curr;
			if ((time_all_now - time_all_now_bf) > 200 * 1000)
			{
				QString time_label;
				time_all_now_bf = time_all_now;
				long long diff = time_all_now - time_all_begin; // 时间差（毫秒）
				long long seconds = diff / 1000000; // 转换为秒

				long long hours = seconds / 3600;
				long long minutes = (seconds % 3600) / 60;
				long long secs = seconds % 60;

				if (hours > 0) {
					time_label = QString("%1h:%2m:%3s").arg(hours).arg(minutes, 2, 10, QChar('0')).arg(secs, 2, 10, QChar('0'));
				}
				else if (minutes > 0) {
					time_label = QString("%1m:%2s").arg(minutes).arg(secs, 2, 10, QChar('0'));
				}
				else {
					time_label = QString("%1s").arg(secs);
				}
				emit send_using_time(time_label);
				if (speed_curr > 1)
				{
					emit send_speed(QString::number(speed_curr, 'f', 1) + "Kpoi/second");
				}
				else
				{
					emit send_speed(QString::number(speed_curr * 1000, 'f', 1) + "poi/second");
				}
				e3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s3;
				e3_time_curr = e3;
				emit send_speed_inf(tr("Points Count:") + QString::number(points_inline_curr) + "\n"
					+ tr("Pre-Process(load data):") + QString::number((float)e1_time_curr / 1000, 'f', 2) + "ms\n"
					+ tr("All-Cal(Interp/Search/ICGN/Copy):") + QString::number((float)e2_time_curr / 1000, 'f', 2) + "ms\n"
					+ tr(":INCLUDING-ICGN:") + QString::number(icgn_time_curr) + "ms\n"
					+ tr("Save:") + QString::number((float)e3_time_curr / 1000, 'f', 2) + "ms");
				emit send_current_points_result( Cal_for_point, Cal_for_line, last_image);

				for (int cs = 0; cs < Cal_for_point.size(); cs++)
				{
					Cal_for_point[cs].clear();
				}
				for (int cs = 0; cs < Cal_for_line.size(); cs++)
				{
					Cal_for_line[cs].clear();
				}
				for (int cs = 0; cs < Cal_for_line_all.size(); cs++)
				{
					Cal_for_line_all[cs].clear();
				}
				emit send_current_result(cal_number, *result_ref, Cal_for_line_all, last_image);
			}
			e3_time_curr_all += e3_time_curr;
			cal_number++;
			loader->advance();
		}
		long long time_all_now = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
		QString time_label;
		time_all_now_bf = time_all_now;
		long long diff = time_all_now - time_all_begin; // 时间差（毫秒）
		long long seconds = diff / 1000000; // 转换为秒

		long long hours = seconds / 3600;
		long long minutes = (seconds % 3600) / 60;
		long long secs = seconds % 60;

		if (hours > 0) {
			time_label = QString("%1h:%2m:%3s").arg(hours).arg(minutes, 2, 10, QChar('0')).arg(secs, 2, 10, QChar('0'));
		}
		else if (minutes > 0) {
			time_label = QString("%1m:%2s").arg(minutes).arg(secs, 2, 10, QChar('0'));
		}
		else {
			time_label = QString("%1s").arg(secs);
		}
		speed_curr = (points_inline_curr_all) / (((float)(e1_time_curr_all + e2_time_curr_all + e3_time_curr_all)) / 1000.0 / 1000.0) / 1000.0;
		if (speed_curr > 1)
		{
			emit send_speed(QString::number(speed_curr, 'f', 1) + "Kpoi/second");
		}
		else
		{
			emit send_speed(QString::number(speed_curr * 1000, 'f', 1) + "poi/second");
		}
		emit send_using_time(time_label);
		points_inline_curr_all = (float)points_inline_curr_all / (float)cal_number;
		emit send_speed_inf(tr("Points Count:") + QString::number(points_inline_curr) + "\n"
			+ tr("Pre-Process(load data):") + QString::number((float)e1_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms\n"
			+ tr("All-Cal(Interp/Search/ICGN/Copy):") + QString::number((float)e2_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms\n"
			+ tr(":INCLUDING-ICGN:") + QString::number((float)icgn_time_curr_all / (float)cal_number, 'f', 1) + "ms\n"
			+ tr("Save:") + QString::number((float)e3_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms");
		emit send_current_result(cal_number - 1, *result_ref, Cal_for_line_all, last_image);
		emit send_current_points_result(Cal_for_point, Cal_for_line, last_image);

		for (int cs = 0; cs < Cal_for_point.size(); cs++)
		{
			Cal_for_point[cs].clear();
		}
		for (int cs = 0; cs < Cal_for_line.size(); cs++)
		{
			Cal_for_line[cs].clear();
		}
		for (int cs = 0; cs < Cal_for_line_all.size(); cs++)
		{
			Cal_for_line_all[cs].clear();
		}
		saver->need_stop = true;
		while (saver->isRunning())
		{
			msleep(1);
		}
		delete saver;
		loader->stop();
		while (loader->isRunning())
		{
			msleep(2);
		}
		delete loader;
	}
	break;
	case 2:
	{	
		if(revi_thread== nullptr)
		{
			break;
		}
		auto time_all_begin = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
		long long time_all_now_bf = time_all_begin;

		float e1_time_curr = 0;
		float e2_time_curr = 0;
		float e3_time_curr = 0;
		float icgn_time_curr = 0;
		int points_inline_curr = 0;

		float e1_time_curr_all = 0;
		float e2_time_curr_all = 0;
		float e3_time_curr_all = 0;
		float icgn_time_curr_all = 0;
		int points_inline_curr_all = 0;
		float speed_curr = 0;
		int cal_number = 0;

		Save_2dThread* saver = new Save_2dThread(data_read_mode);
		saver->start();

		while (1)
		{
			if (need_stop)
			{
				revi_thread->stop();
				break;
			}
			if (has_used_s1)
			{
				s1 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
				has_used_s1 = false;
			}
			auto imgData = revi_thread->getCurrentImage_once(0);
			if (!imgData)
			{
				continue;
			}
			if (cal_number == 0)
			{
				revi_thread->re_set_rate();
				time_zero = imgData->time;
			}
			cur_I = &imgData->image;
			if (!cur_I->load_valid_image)
			{
				continue;
			}
			cur_I->copy_fftwplan(Ref_image);
			has_used_s1 = true;
			if (!need_save)
			{
				delete result_now;
				result_now = NULL;
			}
			result_now = new DIC::Image2D_Result(Ref_image->eg_mat.cols(), Ref_image->eg_mat.rows());
			result_now->alloc_mem_result_and_before_vec(alloc_map);
			copybefore_result(result_ref, result_now);

			long long time_echo = 0;
			long long time_cos = 0;
			bool has_cal = false;
			Camera_params cam_p = Camera_params();
			if (Calibration_number != 0)
			{
				has_cal = true;
				cam_p = Calibration_params[0];
			}
			auto e1 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s1;
			auto s2 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
			DIC::DIC_algorithm::calculation_2D_global(Ref_image,
				cur_I,
				sind_points_for_Cal,
				result_now,
				Parm_for_Cal,
				line_all_cal.size() != 0,
				&time_echo,
				&time_cos,
				has_cal,
				cam_p);
			last_image = cur_I->cv_mat;
			long long time_all_now = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
			auto e2 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s2;
			auto s3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();

			result_ref->quick_copy(*result_now);
			
			cur_I->file_path = std::string(QString::number(cal_number).toUtf8());
			if (need_save)
			{
				while (saver->index_list.size() != 0)
				{
					msleep(1);
				}
				cur_I->imag_info.system_time = imgData->time - time_zero;
				saver->get_save_2d_result(save_path, cal_number, QString::fromUtf8(cur_I->file_path), result_now, Parm_for_Cal.interval, cur_I->ms_point, cur_I->imag_info);
			}


			for (int cs = 0; cs < point_cal.size(); cs++)
			{
				if (!exist_result[cs] && result_now->at_result_valid(point_cal[cs].x, point_cal[cs].y) && result_now->at_result(point_cal[cs].x, point_cal[cs].y).valid)
				{
					ref_result[cs] = result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_pixel;
					exist_result[cs] = true;
				}
				if (result_now->at_result(point_cal[cs].x, point_cal[cs].y).valid)
				{
					Cal_for_point[cs].push_back(Point_2D_struct_d(result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_pixel.x
						, result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_pixel.y
						, result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_pixel.x - ref_result[cs].x
						, result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_pixel.y - ref_result[cs].y,
						sqrt((result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_pixel.x - ref_result[cs].x) * (result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_pixel.x - ref_result[cs].x)
							+ (result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_pixel.y - ref_result[cs].y) * (result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_pixel.y - ref_result[cs].y))
						, ((float)imgData->time - (float)time_zero) / 100000000.0));
				}
				else
				{
					Cal_for_point[cs].push_back(Point_2D_struct_d());
				}

			}

			for (int cs = 0; cs < line_cal.size(); cs++)
			{

				if (!exist_result_line[cs]
					&& result_now->at_result_valid(line_cal[cs].x[0], line_cal[cs].y[0]) && result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).valid
					&& result_now->at_result_valid(line_cal[cs].x[1], line_cal[cs].y[1])
					&& result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).valid)
				{
					double dx = result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).Cur_pixel.x - result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).Cur_pixel.x;
					double dy = result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).Cur_pixel.y - result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).Cur_pixel.y;

					double theta = -atan2(dx, dy) / M_PI * 180.0;
					double length = sqrt(dx * dx + dy * dy);

					ref_result_line[cs].l = length;
					ref_result_line[cs].theta = theta;

					exist_result_line[cs] = true;
					ref_result_line_theta[cs] = theta;
					ref_result_line_theta_d[cs] = 0;
				}
				std::vector<float> x_for_re_vec;
				std::vector<float> y_for_re_vec;
				float l_for_re_vec;
				float dl_for_re_vec;
				float theta_for_re_vec;
				float dtheta_for_re_vec;
				for (int ps = 0; ps < 2; ps++)
				{
					if (result_now->at_result_valid(line_cal[cs].x[ps], line_cal[cs].y[ps]) && result_now->at_result(line_cal[cs].x[ps], line_cal[cs].y[ps]).valid)
					{
						x_for_re_vec.push_back(result_now->at_result(line_cal[cs].x[ps], line_cal[cs].y[ps]).Cur_pixel.x);
						y_for_re_vec.push_back(result_now->at_result(line_cal[cs].x[ps], line_cal[cs].y[ps]).Cur_pixel.y);
					}
					else
					{
						x_for_re_vec.push_back(NAN);
						y_for_re_vec.push_back(NAN);
					}
				}
				if (result_now->at_result_valid(line_cal[cs].x[0], line_cal[cs].y[0]) && result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).valid
					&& result_now->at_result_valid(line_cal[cs].x[1], line_cal[cs].y[1])
					&& result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).valid)
				{
					double dx = result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).Cur_pixel.x - result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).Cur_pixel.x;
					double dy = result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).Cur_pixel.y - result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).Cur_pixel.y;

					double l_npw = sqrt(dx * dx + dy * dy);
					double cur_theta = -atan2(dx, dy) / M_PI * 180.0;
					double dtheta = cur_theta - ref_result_line_theta[cs];
					while (dtheta > 180) dtheta -= 360;
					while (dtheta < -180) dtheta += 360;
					dtheta += ref_result_line_theta_d[cs];
					ref_result_line_theta[cs] = cur_theta;
					ref_result_line_theta_d[cs] = dtheta;
					l_for_re_vec = l_npw;
					dl_for_re_vec = (l_npw - ref_result_line[cs].l) / ref_result_line[cs].l;
					theta_for_re_vec = ref_result_line[cs].theta + dtheta;
					dtheta_for_re_vec = dtheta;
				}
				else
				{
					l_for_re_vec = NAN;
					dl_for_re_vec = NAN;
					theta_for_re_vec = NAN;
					dtheta_for_re_vec = NAN;
				}
				Cal_for_line[cs].push_back(Point_2D_struct_line(x_for_re_vec, y_for_re_vec, l_for_re_vec, theta_for_re_vec
					, dl_for_re_vec, dtheta_for_re_vec, ((float)imgData->time - (float)time_zero) / 100000000.0));
			}

			for (int cs = 0; cs < line_all_cal.size(); cs++)
			{
				Cal_for_line_all[cs].push_back({});
				Cal_for_line_all[cs].back().resize(line_all_cal[cs].size());
				for (int ps = 0; ps < line_all_cal[cs].size(); ps++)
				{
					if (result_now->at_result_valid(line_all_cal[cs][ps].x[0], line_all_cal[cs][ps].y[0]) && result_now->at_result(line_all_cal[cs][ps].x[0], line_all_cal[cs][ps].y[0]).valid
						&& result_now->at_result_valid(line_all_cal[cs][ps].x[1], line_all_cal[cs][ps].y[1]) && result_now->at_result(line_all_cal[cs][ps].x[1], line_all_cal[cs][ps].y[1]).valid
						&& result_now->at_result_valid(line_all_cal[cs][ps].x[2], line_all_cal[cs][ps].y[2]) && result_now->at_result(line_all_cal[cs][ps].x[2], line_all_cal[cs][ps].y[2]).valid
						&& result_now->at_result_valid(line_all_cal[cs][ps].x[3], line_all_cal[cs][ps].y[3]) && result_now->at_result(line_all_cal[cs][ps].x[3], line_all_cal[cs][ps].y[3]).valid)
					{
						float dxcc = NAN, dycc = NAN, dtcc = NAN;
						float xcc = result_now->at_result(line_all_cal[cs][ps].x[0], line_all_cal[cs][ps].y[0]).Cur_pixel.x * line_all_cal[cs][ps].coff[0]
							+ result_now->at_result(line_all_cal[cs][ps].x[1], line_all_cal[cs][ps].y[1]).Cur_pixel.x * line_all_cal[cs][ps].coff[1]
							+ result_now->at_result(line_all_cal[cs][ps].x[2], line_all_cal[cs][ps].y[2]).Cur_pixel.x * line_all_cal[cs][ps].coff[2]
							+ result_now->at_result(line_all_cal[cs][ps].x[3], line_all_cal[cs][ps].y[3]).Cur_pixel.x * line_all_cal[cs][ps].coff[3];
						float ycc = result_now->at_result(line_all_cal[cs][ps].x[0], line_all_cal[cs][ps].y[0]).Cur_pixel.y * line_all_cal[cs][ps].coff[0]
							+ result_now->at_result(line_all_cal[cs][ps].x[1], line_all_cal[cs][ps].y[1]).Cur_pixel.y * line_all_cal[cs][ps].coff[1]
							+ result_now->at_result(line_all_cal[cs][ps].x[2], line_all_cal[cs][ps].y[2]).Cur_pixel.y * line_all_cal[cs][ps].coff[2]
							+ result_now->at_result(line_all_cal[cs][ps].x[3], line_all_cal[cs][ps].y[3]).Cur_pixel.y * line_all_cal[cs][ps].coff[3];
						if (exist_result_line_all[cs] && !isnan(ref_result_line_all[cs][ps].x) && !isnan(ref_result_line_all[cs][ps].y))
						{
							dxcc = xcc - ref_result_line_all[cs][ps].x;
							dycc = ycc - ref_result_line_all[cs][ps].y;
							dtcc = sqrt(dxcc * dxcc + dycc * dycc);
						}
						else
						{
							dxcc = 0;
							dycc = 0;
							dtcc = 0;
						}
						Cal_for_line_all[cs].back()[ps] = (Point_2D_struct_line_all(xcc, ycc, dxcc, dycc, dtcc, line_all_cal[cs][ps].l, ((float)imgData->time - (float)time_zero) / 100000000.0));
					}
					else
					{
						Cal_for_line_all[cs].back()[ps] = (Point_2D_struct_line_all(NAN, NAN, NAN, NAN, NAN, line_all_cal[cs][ps].l, ((float)imgData->time - (float)time_zero) / 100000000.0));
					}
				}
				if (!exist_result_line_all[cs])
				{
					ref_result_line_all[cs] = Cal_for_line_all[cs].back();
					exist_result_line_all[cs] = true;
				}
			}
			auto e3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s3;
			speed_curr = ((float)(result_now->valid_points)) / (((float)(e1 + e2 + e3)) / 1000.0 / 1000.0) / 1000.0;
			e1_time_curr = e1;
			e2_time_curr = e2;
			e3_time_curr = e3;
			e1_time_curr_all += e1_time_curr;
			e2_time_curr_all += e2_time_curr;
			points_inline_curr = (result_now->valid_points);
			points_inline_curr_all += points_inline_curr;
			icgn_time_curr = time_cos;
			icgn_time_curr_all += icgn_time_curr;
			if ((time_all_now - time_all_now_bf) > 200 * 1000)
			{
				QString time_label;
				time_all_now_bf = time_all_now;
				long long diff = time_all_now - time_all_begin; // 时间差（毫秒）
				long long seconds = diff / 1000000; // 转换为秒

				long long hours = seconds / 3600;
				long long minutes = (seconds % 3600) / 60;
				long long secs = seconds % 60;

				if (hours > 0) {
					time_label = QString("%1h:%2m:%3s").arg(hours).arg(minutes, 2, 10, QChar('0')).arg(secs, 2, 10, QChar('0'));
				}
				else if (minutes > 0) {
					time_label = QString("%1m:%2s").arg(minutes).arg(secs, 2, 10, QChar('0'));
				}
				else {
					time_label = QString("%1s").arg(secs);
				}
				emit send_using_time(time_label);
				if (speed_curr > 1)
				{
					emit send_speed(QString::number(speed_curr, 'f', 1) + "Kpoi/second");
				}
				else
				{
					emit send_speed(QString::number(speed_curr * 1000, 'f', 1) + "poi/second");
				}
				e3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s3;
				e3_time_curr = e3;
				emit send_speed_inf(tr("Points Count:") + QString::number(points_inline_curr) + "\n"
					+ tr("Pre-Process(load data):") + QString::number((float)e1_time_curr / 1000, 'f', 2) + "ms\n"
					+ tr("All-Cal(Interp/Search/ICGN/Copy):") + QString::number((float)e2_time_curr / 1000, 'f', 2) + "ms\n"
					+ tr(":INCLUDING-ICGN:") + QString::number(icgn_time_curr) + "ms\n"
					+ tr("Save:") + QString::number((float)e3_time_curr / 1000, 'f', 2) + "ms");
				emit send_current_result(cal_number, *result_ref, Cal_for_line_all, last_image);
				
				emit send_current_points_result(Cal_for_point,Cal_for_line, last_image);

				for (int cs = 0; cs < Cal_for_point.size(); cs++)
				{
					Cal_for_point[cs].clear();
				}
				for (int cs = 0; cs < Cal_for_line.size(); cs++)
				{
					Cal_for_line[cs].clear();
				}
				for (int cs = 0; cs < Cal_for_line_all.size(); cs++)
				{
					Cal_for_line_all[cs].clear();
				}
			}
			e3_time_curr_all += e3_time_curr;
			cal_number++;
			revi_thread->advance_once(0);
		}
		long long time_all_now = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
		QString time_label;
		time_all_now_bf = time_all_now;
		long long diff = time_all_now - time_all_begin; // 时间差（毫秒）
		long long seconds = diff / 1000000; // 转换为秒

		long long hours = seconds / 3600;
		long long minutes = (seconds % 3600) / 60;
		long long secs = seconds % 60;

		if (hours > 0) {
			time_label = QString("%1h:%2m:%3s").arg(hours).arg(minutes, 2, 10, QChar('0')).arg(secs, 2, 10, QChar('0'));
		}
		else if (minutes > 0) {
			time_label = QString("%1m:%2s").arg(minutes).arg(secs, 2, 10, QChar('0'));
		}
		else {
			time_label = QString("%1s").arg(secs);
		}
		speed_curr = (points_inline_curr_all) / (((float)(e1_time_curr_all + e2_time_curr_all + e3_time_curr_all)) / 1000.0 / 1000.0) / 1000.0;
		if (speed_curr > 1)
		{
			emit send_speed(QString::number(speed_curr, 'f', 1) + "Kpoi/second");
		}
		else
		{
			emit send_speed(QString::number(speed_curr * 1000, 'f', 1) + "poi/second");
		}
		emit send_using_time(time_label);
		points_inline_curr_all = (float)points_inline_curr_all / (float)cal_number;
		emit send_speed_inf(tr("Points Count:") + QString::number(points_inline_curr) + "\n"
			+ tr("Pre-Process(load data):") + QString::number((float)e1_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms\n"
			+ tr("All-Cal(Interp/Search/ICGN/Copy):") + QString::number((float)e2_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms\n"
			+ tr(":INCLUDING-ICGN:") + QString::number((float)icgn_time_curr_all / (float)cal_number, 'f', 1) + "ms\n"
			+ tr("Save:") + QString::number((float)e3_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms");
		emit send_current_result(cal_number - 1, *result_ref, Cal_for_line_all, last_image);
		emit send_current_points_result(Cal_for_point, Cal_for_line, last_image);

		for (int cs = 0; cs < Cal_for_point.size(); cs++)
		{
			Cal_for_point[cs].clear();
		}
		for (int cs = 0; cs < Cal_for_line.size(); cs++)
		{
			Cal_for_line[cs].clear();
		}
		for (int cs = 0; cs < Cal_for_line_all.size(); cs++)
		{
			Cal_for_line_all[cs].clear();
		}
		revi_thread->stop();
		saver->need_stop = true;
		while (saver->isRunning())
		{
			msleep(1);
		}
		delete saver;
	}
	break;
	case 3:
	{
		std::vector<DIC_Result_2D_struct_point> point_result;
		point_result.resize(sind_points_for_Cal.size());
		for (int cs = 0; cs < point_result.size(); cs++)
		{
			if (result_ref->at_result_valid(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y)
				&& result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).valid)
			{
				point_result[cs].Index_pixel.x = sind_points_for_Cal[cs].pos.x;
				point_result[cs].Index_pixel.y = sind_points_for_Cal[cs].pos.y;
				point_result[cs].Cur_pixel = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).Cur_pixel;
				point_result[cs].Displace_pixel = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).Displace_pixel;
				point_result[cs].dudp1 = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).dudp1;
				point_result[cs].dudp2 = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).dudp2;
				point_result[cs].dudp3 = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).dudp3;
				point_result[cs].dudp4 = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).dudp4;
				point_result[cs].dudp5 = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).dudp5;
				point_result[cs].dvdp1 = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).dvdp1;
				point_result[cs].dvdp2 = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).dvdp2;
				point_result[cs].dvdp3 = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).dvdp3;
				point_result[cs].dvdp4 = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).dvdp4;
				point_result[cs].dvdp5 = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).dvdp5;
				point_result[cs].valid = true;
			}
			else
			{
				point_result[cs].valid = false;
			}
		}
		auto time_all_begin = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
		long long time_all_now_bf = time_all_begin;

		float e1_time_curr = 0;
		float e2_time_curr = 0;
		float e3_time_curr = 0;
		float icgn_time_curr = 0;
		int points_inline_curr = 0;

		float e1_time_curr_all = 0;
		float e2_time_curr_all = 0;
		float e3_time_curr_all = 0;
		float icgn_time_curr_all = 0;
		int points_inline_curr_all = 0;
		float speed_curr = 0;
		int cur_index = 1;
		int cal_number = 0;
		ImageLoaderThread* loader = new ImageLoaderThread(Image_file_serial, data_read_mode, Image_file_serial_point, Image_file_serial_struct);
		loader->start();

		while (1)
		{
			auto imgData = loader->getCurrentImage();
			if (imgData)
			{
				break;
			}
		}
		loader->advance();

		for (cur_index = 1; cur_index < Image_file_serial.size(); cur_index++)
		{
			if (need_stop)
			{
				loader->stop();
				break;
			}
			if (has_used_s1)
			{
				s1 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
				has_used_s1 = false;
			}
			auto imgData = loader->getCurrentImage();
			if (!imgData)
			{
				cur_index--;
				continue;
			}
			cur_I = &imgData->image;
			if (!cur_I->load_valid_image)
			{
				continue;
			}

			if (cur_index == 1)
			{
				time_zero = imgData->image.imag_info.camera_time;
			}
			float time_de = cur_index + 1;
			if (time_zero != -1 && imgData->image.imag_info.real_time)
			{
				time_de = (float)(imgData->image.imag_info.camera_time - time_zero) / 100000000.0;
			}
			cur_I->copy_fftwplan(Ref_image);
			has_used_s1 = true;

			long long time_echo = 0;
			long long time_cos = 0;
			bool has_cal = false;
			Camera_params cam_p = Camera_params();
			if (Calibration_number != 0)
			{
				has_cal = true;
				cam_p = Calibration_params[0];
			}
			auto e1 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s1;
			auto s2 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
			DIC::DIC_algorithm::calculation_2D_global_point(Ref_image,
				cur_I,
				sind_points_for_Cal,
				&point_result,
				Parm_for_Cal,
				&time_echo,
				&time_cos,
				has_cal,
				cam_p);
			last_image = cur_I->cv_mat;
			long long time_all_now = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
			auto e2 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s2;
			auto s3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();


			int vliad_ns = 0;
			for (int cs = 0; cs < point_cal.size(); cs++)
			{
				if (!exist_result[cs] && point_result[point_index[cs]].valid)
				{
					ref_result[cs] = point_result[point_index[cs]].Cur_pixel;
					exist_result[cs] = true;
				}
				if (point_result[point_index[cs]].valid)
				{
					Cal_for_point[cs].push_back(Point_2D_struct_d(point_result[point_index[cs]].Cur_pixel.x, point_result[point_index[cs]].Cur_pixel.y
						, point_result[point_index[cs]].Cur_pixel.x - ref_result[cs].x, point_result[point_index[cs]].Cur_pixel.y - ref_result[cs].y,
						sqrt((point_result[point_index[cs]].Cur_pixel.x - ref_result[cs].x)* (point_result[point_index[cs]].Cur_pixel.x - ref_result[cs].x)
							+ (point_result[point_index[cs]].Cur_pixel.y - ref_result[cs].y) * (point_result[point_index[cs]].Cur_pixel.y - ref_result[cs].y))
						, -time_de));
					vliad_ns++;
				}
				else
				{
					Cal_for_point[cs].push_back(Point_2D_struct_d());
				}

			}

			for (int cs = 0; cs < line_cal.size(); cs++)
			{

				if (!exist_result_line[cs]
					&& point_result[linet_index[cs][0]].valid
					&& point_result[linet_index[cs][1]].valid)
				{
					double dx = point_result[linet_index[cs][1]].Cur_pixel.x - point_result[linet_index[cs][0]].Cur_pixel.x;
					double dy = point_result[linet_index[cs][1]].Cur_pixel.y - point_result[linet_index[cs][0]].Cur_pixel.y;

					double theta = -atan2(dx, dy) / M_PI * 180.0;
					double length = sqrt(dx * dx + dy * dy);

					ref_result_line[cs].l = length;
					ref_result_line[cs].theta = theta;

					exist_result_line[cs] = true;
					ref_result_line_theta[cs] = theta;
					ref_result_line_theta_d[cs] = 0;
				}
				std::vector<float> x_for_re_vec;
				std::vector<float> y_for_re_vec;
				float l_for_re_vec;
				float dl_for_re_vec;
				float theta_for_re_vec;
				float dtheta_for_re_vec;
				for (int ps = 0; ps < 2; ps++)
				{
					if (point_result[linet_index[cs][ps]].valid)
					{
						x_for_re_vec.push_back(point_result[linet_index[cs][ps]].Cur_pixel.x);
						y_for_re_vec.push_back(point_result[linet_index[cs][ps]].Cur_pixel.y);
					}
					else
					{
						x_for_re_vec.push_back(NAN);
						y_for_re_vec.push_back(NAN);
					}
				}
				if (point_result[linet_index[cs][0]].valid
					&& point_result[linet_index[cs][1]].valid)
				{
					double dx = point_result[linet_index[cs][1]].Cur_pixel.x - point_result[linet_index[cs][0]].Cur_pixel.x;
					double dy = point_result[linet_index[cs][1]].Cur_pixel.y - point_result[linet_index[cs][0]].Cur_pixel.y;

					double l_npw = sqrt(dx * dx + dy * dy);
					double cur_theta = -atan2(dx, dy) / M_PI * 180.0;
					double dtheta = cur_theta - ref_result_line_theta[cs];
					while (dtheta > 180) dtheta -= 360;
					while (dtheta < -180) dtheta += 360;
					dtheta += ref_result_line_theta_d[cs];
					ref_result_line_theta[cs] = cur_theta;
					ref_result_line_theta_d[cs] = dtheta;
					theta_for_re_vec = ref_result_line[cs].theta + dtheta;
					dtheta_for_re_vec = dtheta;
					l_for_re_vec = l_npw;
					dl_for_re_vec = (l_npw - ref_result_line[cs].l) / ref_result_line[cs].l;
				}
				else
				{
					l_for_re_vec = NAN;
					dl_for_re_vec = NAN;
					theta_for_re_vec = NAN;
					dtheta_for_re_vec = NAN;
				}
				Cal_for_line[cs].push_back(Point_2D_struct_line(x_for_re_vec, y_for_re_vec, l_for_re_vec
					, theta_for_re_vec, dl_for_re_vec, dtheta_for_re_vec, -time_de));
			}

			auto e3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s3;
			speed_curr = ((float)(vliad_ns)) / (((float)(e1 + e2 + e3)) / 1000.0 / 1000.0) / 1000.0;
			e1_time_curr = e1;
			e2_time_curr = e2;
			e3_time_curr = e3;
			e1_time_curr_all += e1_time_curr;
			e2_time_curr_all += e2_time_curr;
			points_inline_curr = (vliad_ns);
			points_inline_curr_all += points_inline_curr;
			icgn_time_curr = time_cos;
			icgn_time_curr_all += icgn_time_curr;
			if ((time_all_now - time_all_now_bf) > 200 * 1000)
			{
				QString time_label;
				time_all_now_bf = time_all_now;
				long long diff = time_all_now - time_all_begin; // 时间差（毫秒）
				long long seconds = diff / 1000000; // 转换为秒

				long long hours = seconds / 3600;
				long long minutes = (seconds % 3600) / 60;
				long long secs = seconds % 60;

				if (hours > 0) {
					time_label = QString("%1h:%2m:%3s").arg(hours).arg(minutes, 2, 10, QChar('0')).arg(secs, 2, 10, QChar('0'));
				}
				else if (minutes > 0) {
					time_label = QString("%1m:%2s").arg(minutes).arg(secs, 2, 10, QChar('0'));
				}
				else {
					time_label = QString("%1s").arg(secs);
				}
				emit send_using_time(time_label);
				if (speed_curr > 1)
				{
					emit send_speed(QString::number(speed_curr, 'f', 1) + "Kpoi/second");
				}
				else
				{
					emit send_speed(QString::number(speed_curr * 1000, 'f', 1) + "poi/second");
				}
				e3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s3;
				e3_time_curr = e3;
				emit send_speed_inf(tr("Points Count:") + QString::number(points_inline_curr) + "\n"
					+ tr("Pre-Process(load data):") + QString::number((float)e1_time_curr / 1000, 'f', 2) + "ms\n"
					+ tr("All-Cal(Interp/Search/ICGN/Copy):") + QString::number((float)e2_time_curr / 1000, 'f', 2) + "ms\n"
					+ tr(":INCLUDING-ICGN:") + QString::number(icgn_time_curr) + "ms\n"
					+ tr("Save:") + QString::number((float)e3_time_curr / 1000, 'f', 2) + "ms");
				emit send_current_points_result(Cal_for_point, Cal_for_line, last_image);
				for (int cs = 0; cs < Cal_for_point.size(); cs++)
				{
					Cal_for_point[cs].clear();
				}
				for (int cs = 0; cs < Cal_for_line.size(); cs++)
				{
					Cal_for_line[cs].clear();
				}
			}
			e3_time_curr_all += e3_time_curr;
			cal_number++;
			loader->advance();
		}
		long long time_all_now = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
		QString time_label;
		time_all_now_bf = time_all_now;
		long long diff = time_all_now - time_all_begin; // 时间差（毫秒）
		long long seconds = diff / 1000000; // 转换为秒

		long long hours = seconds / 3600;
		long long minutes = (seconds % 3600) / 60;
		long long secs = seconds % 60;

		if (hours > 0) {
			time_label = QString("%1h:%2m:%3s").arg(hours).arg(minutes, 2, 10, QChar('0')).arg(secs, 2, 10, QChar('0'));
		}
		else if (minutes > 0) {
			time_label = QString("%1m:%2s").arg(minutes).arg(secs, 2, 10, QChar('0'));
		}
		else {
			time_label = QString("%1s").arg(secs);
		}
		speed_curr = (points_inline_curr_all) / (((float)(e1_time_curr_all + e2_time_curr_all + e3_time_curr_all)) / 1000.0 / 1000.0) / 1000.0;
		if (speed_curr > 1)
		{
			emit send_speed(QString::number(speed_curr, 'f', 1) + "Kpoi/second");
		}
		else
		{
			emit send_speed(QString::number(speed_curr * 1000, 'f', 1) + "poi/second");
		}
		emit send_using_time(time_label);
		points_inline_curr_all = (float)points_inline_curr_all / (float)cal_number;
		emit send_speed_inf(tr("Points Count:") + QString::number(points_inline_curr) + "\n"
			+ tr("Pre-Process(load data):") + QString::number((float)e1_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms\n"
			+ tr("All-Cal(Interp/Search/ICGN/Copy):") + QString::number((float)e2_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms\n"
			+ tr(":INCLUDING-ICGN:") + QString::number((float)icgn_time_curr_all / (float)cal_number, 'f', 1) + "ms\n"
			+ tr("Save:") + QString::number((float)e3_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms");
		emit send_current_points_result(Cal_for_point, Cal_for_line, last_image);
		for (int cs = 0; cs < Cal_for_point.size(); cs++)
		{
			Cal_for_point[cs].clear();
		}
		for (int cs = 0; cs < Cal_for_line.size(); cs++)
		{
			Cal_for_line[cs].clear();
		}
		loader->stop();
		while (loader->isRunning())
		{
			msleep(2);
		}
		delete loader;
	}
	break;
	case 4:
	{
		std::vector<DIC_Result_2D_struct_point> point_result;
		point_result.resize(sind_points_for_Cal.size());
		for (int cs = 0; cs < point_result.size(); cs++)
		{
			if (result_ref->at_result_valid(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y)
				&& result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).valid)
			{
				point_result[cs].Index_pixel.x = sind_points_for_Cal[cs].pos.x;
				point_result[cs].Index_pixel.y = sind_points_for_Cal[cs].pos.y;
				point_result[cs].Cur_pixel = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).Cur_pixel;
				point_result[cs].Displace_pixel = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).Displace_pixel;
				point_result[cs].dudp1 = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).dudp1;
				point_result[cs].dudp2 = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).dudp2;
				point_result[cs].dudp3 = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).dudp3;
				point_result[cs].dudp4 = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).dudp4;
				point_result[cs].dudp5 = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).dudp5;
				point_result[cs].dvdp1 = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).dvdp1;
				point_result[cs].dvdp2 = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).dvdp2;
				point_result[cs].dvdp3 = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).dvdp3;
				point_result[cs].dvdp4 = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).dvdp4;
				point_result[cs].dvdp5 = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).dvdp5;
				point_result[cs].valid = true;
			}
			else
			{
				point_result[cs].valid = false;
			}
		}
		auto time_all_begin = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
		long long time_all_now_bf = time_all_begin;

		float e1_time_curr = 0;
		float e2_time_curr = 0;
		float e3_time_curr = 0;
		float icgn_time_curr = 0;
		int points_inline_curr = 0;

		float e1_time_curr_all = 0;
		float e2_time_curr_all = 0;
		float e3_time_curr_all = 0;
		float icgn_time_curr_all = 0;
		int points_inline_curr_all = 0;
		float speed_curr = 0;
		int cal_number = 0;
		ImageLoaderThread_update* loader = new ImageLoaderThread_update(Image_file, data_read_mode, filters, Image_file_last);
		loader->start();

		while (1)
		{
			if (need_stop)
			{
				loader->stop();
				break;
			}
			if (has_used_s1)
			{
				s1 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
				has_used_s1 = false;
			}
			auto imgData = loader->getCurrentImage();
			if (!imgData)
			{
				continue;
			}
			cur_I = &imgData->image;
			if (!cur_I->load_valid_image)
			{
				continue;
			}
			if (cal_number == 0)
			{
				time_zero = imgData->image.imag_info.camera_time;
			}
			float time_de = cal_number + 1;
			if (time_zero != -1 && imgData->image.imag_info.real_time)
			{
				time_de = (float)(imgData->image.imag_info.camera_time - time_zero) / 100000000.0;
			}
			cur_I->copy_fftwplan(Ref_image);
			has_used_s1 = true;

			long long time_echo = 0;
			long long time_cos = 0;
			bool has_cal = false;
			Camera_params cam_p = Camera_params();
			if (Calibration_number != 0)
			{
				has_cal = true;
				cam_p = Calibration_params[0];
			}
			auto e1 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s1;
			auto s2 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
			DIC::DIC_algorithm::calculation_2D_global_point(Ref_image,
				cur_I,
				sind_points_for_Cal,
				&point_result,
				Parm_for_Cal,
				&time_echo,
				&time_cos,
				has_cal,
				cam_p);
			last_image = cur_I->cv_mat;
			long long time_all_now = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
			auto e2 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s2;
			auto s3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();

			int vliad_ns = 0;
			for (int cs = 0; cs < point_cal.size(); cs++)
			{
				if (!exist_result[cs] && point_result[point_index[cs]].valid)
				{
					ref_result[cs] = point_result[point_index[cs]].Cur_pixel;
					exist_result[cs] = true;
				}
				if (point_result[point_index[cs]].valid)
				{
					Cal_for_point[cs].push_back(Point_2D_struct_d(point_result[point_index[cs]].Cur_pixel.x, point_result[point_index[cs]].Cur_pixel.y
						, point_result[point_index[cs]].Cur_pixel.x - ref_result[cs].x, point_result[point_index[cs]].Cur_pixel.y - ref_result[cs].y,
						sqrt((point_result[point_index[cs]].Cur_pixel.x - ref_result[cs].x)* (point_result[point_index[cs]].Cur_pixel.x - ref_result[cs].x)
							+ (point_result[point_index[cs]].Cur_pixel.y - ref_result[cs].y) * (point_result[point_index[cs]].Cur_pixel.y - ref_result[cs].y)),
						-time_de));
					vliad_ns++;
				}
				else
				{
					Cal_for_point[cs].push_back(Point_2D_struct_d());
				}

			}

			for (int cs = 0; cs < line_cal.size(); cs++)
			{
				if (!exist_result_line[cs]
					&& point_result[linet_index[cs][0]].valid
					&& point_result[linet_index[cs][1]].valid)
				{
					double dx = point_result[linet_index[cs][1]].Cur_pixel.x - point_result[linet_index[cs][0]].Cur_pixel.x;
					double dy = point_result[linet_index[cs][1]].Cur_pixel.y - point_result[linet_index[cs][0]].Cur_pixel.y;

					double theta = -atan2(dx, dy) / M_PI * 180.0;
					double length = sqrt(dx * dx + dy * dy);

					ref_result_line[cs].l = length;
					ref_result_line[cs].theta = theta;

					exist_result_line[cs] = true;
					ref_result_line_theta[cs] = theta;
					ref_result_line_theta_d[cs] = 0;
				}
				std::vector<float> x_for_re_vec;
				std::vector<float> y_for_re_vec;
				float l_for_re_vec;
				float dl_for_re_vec;
				float theta_for_re_vec;
				float dtheta_for_re_vec;
				for (int ps = 0; ps < 2; ps++)
				{
					if (point_result[linet_index[cs][ps]].valid)
					{
						x_for_re_vec.push_back(point_result[linet_index[cs][ps]].Cur_pixel.x);
						y_for_re_vec.push_back(point_result[linet_index[cs][ps]].Cur_pixel.y);
					}
					else
					{
						x_for_re_vec.push_back(NAN);
						y_for_re_vec.push_back(NAN);
					}
				}
				if (point_result[linet_index[cs][0]].valid
					&& point_result[linet_index[cs][1]].valid)
				{
					double dx = point_result[linet_index[cs][1]].Cur_pixel.x - point_result[linet_index[cs][0]].Cur_pixel.x;
					double dy = point_result[linet_index[cs][1]].Cur_pixel.y - point_result[linet_index[cs][0]].Cur_pixel.y;

					double l_npw = sqrt(dx * dx + dy * dy);
					double cur_theta = -atan2(dx, dy) / M_PI * 180.0;
					double dtheta = cur_theta - ref_result_line_theta[cs];
					while (dtheta > 180) dtheta -= 360;
					while (dtheta < -180) dtheta += 360;
					dtheta += ref_result_line_theta_d[cs];
					ref_result_line_theta[cs] = cur_theta;
					ref_result_line_theta_d[cs] = dtheta;
					l_for_re_vec = l_npw;
					dl_for_re_vec = (l_npw - ref_result_line[cs].l) / ref_result_line[cs].l;
					theta_for_re_vec = ref_result_line[cs].theta + dtheta;
					dtheta_for_re_vec = dtheta;
				}
				else
				{
					l_for_re_vec = NAN;
					dl_for_re_vec = NAN;
					theta_for_re_vec = NAN;
					dtheta_for_re_vec = NAN;
				}
				Cal_for_line[cs].push_back(Point_2D_struct_line(x_for_re_vec, y_for_re_vec, l_for_re_vec, theta_for_re_vec
					, dl_for_re_vec, dtheta_for_re_vec, -time_de));
			}


			auto e3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s3;
			speed_curr = ((float)(vliad_ns)) / (((float)(e1 + e2 + e3)) / 1000.0 / 1000.0) / 1000.0;
			e1_time_curr = e1;
			e2_time_curr = e2;
			e3_time_curr = e3;
			e1_time_curr_all += e1_time_curr;
			e2_time_curr_all += e2_time_curr;
			points_inline_curr = (vliad_ns);
			points_inline_curr_all += points_inline_curr;
			icgn_time_curr = time_cos;
			icgn_time_curr_all += icgn_time_curr;
			if ((time_all_now - time_all_now_bf) > 200 * 1000)
			{
				QString time_label;
				time_all_now_bf = time_all_now;
				long long diff = time_all_now - time_all_begin; // 时间差（毫秒）
				long long seconds = diff / 1000000; // 转换为秒

				long long hours = seconds / 3600;
				long long minutes = (seconds % 3600) / 60;
				long long secs = seconds % 60;

				if (hours > 0) {
					time_label = QString("%1h:%2m:%3s").arg(hours).arg(minutes, 2, 10, QChar('0')).arg(secs, 2, 10, QChar('0'));
				}
				else if (minutes > 0) {
					time_label = QString("%1m:%2s").arg(minutes).arg(secs, 2, 10, QChar('0'));
				}
				else {
					time_label = QString("%1s").arg(secs);
				}
				emit send_using_time(time_label);
				if (speed_curr > 1)
				{
					emit send_speed(QString::number(speed_curr, 'f', 1) + "Kpoi/second");
				}
				else
				{
					emit send_speed(QString::number(speed_curr * 1000, 'f', 1) + "poi/second");
				}
				e3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s3;
				e3_time_curr = e3;
				emit send_speed_inf(tr("Points Count:") + QString::number(points_inline_curr) + "\n"
					+ tr("Pre-Process(load data):") + QString::number((float)e1_time_curr / 1000, 'f', 2) + "ms\n"
					+ tr("All-Cal(Interp/Search/ICGN/Copy):") + QString::number((float)e2_time_curr / 1000, 'f', 2) + "ms\n"
					+ tr(":INCLUDING-ICGN:") + QString::number(icgn_time_curr) + "ms\n"
					+ tr("Save:") + QString::number((float)e3_time_curr / 1000, 'f', 2) + "ms");
				emit send_current_points_result(Cal_for_point, Cal_for_line, last_image);
				for (int cs = 0; cs < Cal_for_point.size(); cs++)
				{
					Cal_for_point[cs].clear();
				}
				for (int cs = 0; cs < Cal_for_line.size(); cs++)
				{
					Cal_for_line[cs].clear();
				}
			}
			e3_time_curr_all += e3_time_curr;
			cal_number++;
			loader->advance();
		}
		long long time_all_now = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
		QString time_label;
		time_all_now_bf = time_all_now;
		long long diff = time_all_now - time_all_begin; // 时间差（毫秒）
		long long seconds = diff / 1000000; // 转换为秒

		long long hours = seconds / 3600;
		long long minutes = (seconds % 3600) / 60;
		long long secs = seconds % 60;

		if (hours > 0) {
			time_label = QString("%1h:%2m:%3s").arg(hours).arg(minutes, 2, 10, QChar('0')).arg(secs, 2, 10, QChar('0'));
		}
		else if (minutes > 0) {
			time_label = QString("%1m:%2s").arg(minutes).arg(secs, 2, 10, QChar('0'));
		}
		else {
			time_label = QString("%1s").arg(secs);
		}
		speed_curr = (points_inline_curr_all) / (((float)(e1_time_curr_all + e2_time_curr_all + e3_time_curr_all)) / 1000.0 / 1000.0) / 1000.0;
		if (speed_curr > 1)
		{
			emit send_speed(QString::number(speed_curr, 'f', 1) + "Kpoi/second");
		}
		else
		{
			emit send_speed(QString::number(speed_curr * 1000, 'f', 1) + "poi/second");
		}
		emit send_using_time(time_label);
		points_inline_curr_all = (float)points_inline_curr_all / (float)cal_number;
		emit send_speed_inf(tr("Points Count:") + QString::number(points_inline_curr) + "\n"
			+ tr("Pre-Process(load data):") + QString::number((float)e1_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms\n"
			+ tr("All-Cal(Interp/Search/ICGN/Copy):") + QString::number((float)e2_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms\n"
			+ tr(":INCLUDING-ICGN:") + QString::number((float)icgn_time_curr_all / (float)cal_number, 'f', 1) + "ms\n"
			+ tr("Save:") + QString::number((float)e3_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms");
		emit send_current_points_result(Cal_for_point, Cal_for_line, last_image);
		
		for (int cs = 0; cs < Cal_for_point.size(); cs++)
		{
			Cal_for_point[cs].clear();
		}
		for (int cs = 0; cs < Cal_for_line.size(); cs++)
		{
			Cal_for_line[cs].clear();
		}
		loader->stop();
		while (loader->isRunning())
		{
			msleep(2);
		}
		delete loader;
	}
	break;
	case 5:
	{
		if (revi_thread == nullptr)
		{
			break;
		}
		auto time_all_begin = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
		long long time_all_now_bf = time_all_begin;

		float e1_time_curr = 0;
		float e2_time_curr = 0;
		float e3_time_curr = 0;
		float icgn_time_curr = 0;
		int points_inline_curr = 0;

		float e1_time_curr_all = 0;
		float e2_time_curr_all = 0;
		float e3_time_curr_all = 0;
		float icgn_time_curr_all = 0;
		int points_inline_curr_all = 0;
		float speed_curr = 0;
		int cal_number = 0;

		std::vector<DIC_Result_2D_struct_point> point_result;
		point_result.resize(sind_points_for_Cal.size());
		for (int cs = 0; cs < point_result.size(); cs++)
		{
			if(result_ref->at_result_valid(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y)
				&& result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).valid)
			{
				point_result[cs].Index_pixel.x = sind_points_for_Cal[cs].pos.x;
				point_result[cs].Index_pixel.y = sind_points_for_Cal[cs].pos.y;
				point_result[cs].Cur_pixel = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).Cur_pixel;
				point_result[cs].Displace_pixel = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).Displace_pixel;
				point_result[cs].dudp1 = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).dudp1;
				point_result[cs].dudp2 = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).dudp2;
				point_result[cs].dudp3 = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).dudp3;
				point_result[cs].dudp4 = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).dudp4;
				point_result[cs].dudp5 = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).dudp5;
				point_result[cs].dvdp1 = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).dvdp1;
				point_result[cs].dvdp2 = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).dvdp2;
				point_result[cs].dvdp3 = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).dvdp3;
				point_result[cs].dvdp4 = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).dvdp4;
				point_result[cs].dvdp5 = result_ref->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).dvdp5;
				point_result[cs].valid = true;
			}
			else
			{
				point_result[cs].valid = false;
			}
		}
		std::vector<std::vector<DIC_Result_2D_struct_point>> Result_Image_vector;
		while (1)
		{
			if (need_stop)
			{
				revi_thread->stop();
				break;
			}
			auto s1 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
			auto imgData = revi_thread->getCurrentImage(0, cocurrent_number);
			if (imgData.size()==0)
			{
				continue;
			}
			if (cal_number == 0)
			{
				revi_thread->re_set_rate();
				time_zero = imgData[0]->time;
			}
			std::vector<DIC::Image2D*>cur_I_serial;
			bool has_valid_image = false;
			for(int psc=0;psc< imgData.size(); psc++)
			{
				cur_I_serial.push_back(&imgData[psc]->image);
				if (!cur_I_serial[psc]->load_valid_image)
				{
					has_valid_image = true;
					break;
				}
				cur_I_serial[psc]->copy_fftwplan(Ref_image);
			}
			if(has_valid_image)
			{
				continue;
			}
			has_used_s1 = true;
			auto e1 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s1;

			long long time_echo = 0;
			long long time_cos = 0;
			bool has_cal = false;
			Camera_params cam_p = Camera_params();
			if (Calibration_number != 0)
			{
				has_cal = true;
				cam_p = Calibration_params[0];
			}
			auto s2 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
			DIC::DIC_algorithm::calculation_2D_global_point_vector(Ref_image,
				cur_I_serial,
				sind_points_for_Cal,
				&point_result,
				Result_Image_vector,
				Parm_for_Cal,
				&time_echo,
				&time_cos,
				has_cal,
				cam_p);
			last_image = cur_I_serial.back()->cv_mat;
			long long time_all_now = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
			auto e2 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s2;
			auto s3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
			int vliad_ns = 0;
			for (int psc = 0; psc < Result_Image_vector.size(); psc++)
			{
				vliad_ns = 0;
				for (int cs = 0; cs < point_cal.size(); cs++)
				{
					if (!exist_result[cs] && Result_Image_vector[psc][point_index[cs]].valid)
					{
						ref_result[cs] = Result_Image_vector[psc][point_index[cs]].Cur_pixel;
						exist_result[cs] = true;
					}
					if (Result_Image_vector[psc][point_index[cs]].valid)
					{
						Cal_for_point[cs].push_back(Point_2D_struct_d(Result_Image_vector[psc][point_index[cs]].Cur_pixel.x, Result_Image_vector[psc][point_index[cs]].Cur_pixel.y
							, Result_Image_vector[psc][point_index[cs]].Cur_pixel.x - ref_result[cs].x, Result_Image_vector[psc][point_index[cs]].Cur_pixel.y - ref_result[cs].y,
							sqrt((Result_Image_vector[psc][point_index[cs]].Cur_pixel.x - ref_result[cs].x)* (Result_Image_vector[psc][point_index[cs]].Cur_pixel.x - ref_result[cs].x)
								+ (Result_Image_vector[psc][point_index[cs]].Cur_pixel.y - ref_result[cs].y) * (Result_Image_vector[psc][point_index[cs]].Cur_pixel.y - ref_result[cs].y))
							, ((float)imgData[psc]->time - (float)time_zero) / 100000000.0));
						vliad_ns++;
					}
					else
					{
						Cal_for_point[cs].push_back(Point_2D_struct_d());
					}

				}

				for (int cs = 0; cs < line_cal.size(); cs++)
				{

					if (!exist_result_line[cs]
						&& point_result[linet_index[cs][0]].valid
						&& point_result[linet_index[cs][1]].valid)
					{
						double dx = point_result[linet_index[cs][1]].Cur_pixel.x - point_result[linet_index[cs][0]].Cur_pixel.x;
						double dy = point_result[linet_index[cs][1]].Cur_pixel.y - point_result[linet_index[cs][0]].Cur_pixel.y;

						double theta = -atan2(dx, dy) / M_PI * 180.0;
						double length = sqrt(dx * dx + dy * dy);

						ref_result_line[cs].l = length;
						ref_result_line[cs].theta = theta;

						exist_result_line[cs] = true;
						ref_result_line_theta[cs] = theta;
						ref_result_line_theta_d[cs] = 0;
					}
					std::vector<float> x_for_re_vec;
					std::vector<float> y_for_re_vec;
					float l_for_re_vec;
					float dl_for_re_vec;
					float theta_for_re_vec;
					float dtheta_for_re_vec;
					for (int ps = 0; ps < 2; ps++)
					{
						if (point_result[linet_index[cs][ps]].valid)
						{
							x_for_re_vec.push_back(point_result[linet_index[cs][ps]].Cur_pixel.x);
							y_for_re_vec.push_back(point_result[linet_index[cs][ps]].Cur_pixel.y);
						}
						else
						{
							x_for_re_vec.push_back(NAN);
							y_for_re_vec.push_back(NAN);
						}
					}
					if (point_result[linet_index[cs][0]].valid
						&& point_result[linet_index[cs][1]].valid)
					{
						double dx = point_result[linet_index[cs][1]].Cur_pixel.x - point_result[linet_index[cs][0]].Cur_pixel.x;
						double dy = point_result[linet_index[cs][1]].Cur_pixel.y - point_result[linet_index[cs][0]].Cur_pixel.y;

						double l_npw = sqrt(dx * dx + dy * dy);
						double cur_theta = -atan2(dx, dy) / M_PI * 180.0;
						double dtheta = cur_theta - ref_result_line_theta[cs];
						while (dtheta > 180) dtheta -= 360;
						while (dtheta < -180) dtheta += 360;
						dtheta += ref_result_line_theta_d[cs];
						ref_result_line_theta[cs] = cur_theta;
						ref_result_line_theta_d[cs] = dtheta;
						l_for_re_vec = l_npw;
						dl_for_re_vec = (l_npw - ref_result_line[cs].l) / ref_result_line[cs].l;
						theta_for_re_vec = ref_result_line[cs].theta + dtheta;
						dtheta_for_re_vec = dtheta;
					}
					else
					{
						l_for_re_vec = NAN;
						dl_for_re_vec = NAN;
						theta_for_re_vec = NAN;
						dtheta_for_re_vec = NAN;
					}
					Cal_for_line[cs].push_back(Point_2D_struct_line(x_for_re_vec, y_for_re_vec, l_for_re_vec, theta_for_re_vec
						, dl_for_re_vec, dtheta_for_re_vec, ((float)imgData[psc]->time - (float)time_zero) / 100000000.0));
				}
			}
			auto e3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s3;
			speed_curr = ((float)(vliad_ns)) / (((float)(e1 + e2 + e3)) / 1000.0 / 1000.0) / 1000.0;
			e1_time_curr = e1;
			e2_time_curr = e2;
			e3_time_curr = e3;
			e1_time_curr_all += e1_time_curr;
			e2_time_curr_all += e2_time_curr;
			points_inline_curr = (vliad_ns);
			points_inline_curr_all += points_inline_curr;
			icgn_time_curr = time_cos;
			icgn_time_curr_all += icgn_time_curr;
			if ((time_all_now - time_all_now_bf) > 200 * 1000)
			{
				QString time_label;
				time_all_now_bf = time_all_now;
				long long diff = time_all_now - time_all_begin; // 时间差（毫秒）
				long long seconds = diff / 1000000; // 转换为秒

				long long hours = seconds / 3600;
				long long minutes = (seconds % 3600) / 60;
				long long secs = seconds % 60;

				if (hours > 0) {
					time_label = QString("%1h:%2m:%3s").arg(hours).arg(minutes, 2, 10, QChar('0')).arg(secs, 2, 10, QChar('0'));
				}
				else if (minutes > 0) {
					time_label = QString("%1m:%2s").arg(minutes).arg(secs, 2, 10, QChar('0'));
				}
				else {
					time_label = QString("%1s").arg(secs);
				}
				emit send_using_time(time_label);
				if (speed_curr > 1)
				{
					emit send_speed(QString::number(speed_curr, 'f', 1) + "Kpoi/second");
				}
				else
				{
					emit send_speed(QString::number(speed_curr * 1000, 'f', 1) + "poi/second");
				}
				emit send_current_points_result(Cal_for_point, Cal_for_line, last_image);
				e3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s3;
				e3_time_curr = e3;
				emit send_speed_inf(tr("Points Count:") + QString::number(points_inline_curr) + "\n"
					+ tr("Pre-Process(load data):") + QString::number((float)e1_time_curr / 1000, 'f', 2) + "ms\n"
					+ tr("All-Cal(Interp/Search/ICGN/Copy):") + QString::number((float)e2_time_curr / 1000, 'f', 2) + "ms\n"
					+ tr(":INCLUDING-ICGN:") + QString::number(icgn_time_curr) + "ms\n"
					+ tr("Save:") + QString::number((float)e3_time_curr / 1000, 'f', 2) + "ms");
				
				for (int cs = 0; cs < Cal_for_point.size(); cs++)
				{
					Cal_for_point[cs].clear();
				}
				for (int cs = 0; cs < Cal_for_line.size(); cs++)
				{
					Cal_for_line[cs].clear();
				}
			}
			revi_thread->advance(0, imgData.size());
			e3_time_curr_all += e3_time_curr;
			cal_number++;
		}
		long long time_all_now = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
		QString time_label;
		time_all_now_bf = time_all_now;
		long long diff = time_all_now - time_all_begin; // 时间差（毫秒）
		long long seconds = diff / 1000000; // 转换为秒

		long long hours = seconds / 3600;
		long long minutes = (seconds % 3600) / 60;
		long long secs = seconds % 60;

		if (hours > 0) {
			time_label = QString("%1h:%2m:%3s").arg(hours).arg(minutes, 2, 10, QChar('0')).arg(secs, 2, 10, QChar('0'));
		}
		else if (minutes > 0) {
			time_label = QString("%1m:%2s").arg(minutes).arg(secs, 2, 10, QChar('0'));
		}
		else {
			time_label = QString("%1s").arg(secs);
		}
		speed_curr = (points_inline_curr_all) / (((float)(e1_time_curr_all + e2_time_curr_all + e3_time_curr_all)) / 1000.0 / 1000.0) / 1000.0;
		if (speed_curr > 1)
		{
			emit send_speed(QString::number(speed_curr, 'f', 1) + "Kpoi/second");
		}
		else
		{
			emit send_speed(QString::number(speed_curr * 1000, 'f', 1) + "poi/second");
		}
		emit send_using_time(time_label);
		points_inline_curr_all = (float)points_inline_curr_all / (float)cal_number;
		emit send_speed_inf(tr("Points Count:") + QString::number(points_inline_curr) + "\n"
			+ tr("Pre-Process(load data):") + QString::number((float)e1_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms\n"
			+ tr("All-Cal(Interp/Search/ICGN/Copy):") + QString::number((float)e2_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms\n"
			+ tr(":INCLUDING-ICGN:") + QString::number((float)icgn_time_curr_all / (float)cal_number, 'f', 1) + "ms\n"
			+ tr("Save:") + QString::number((float)e3_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms");
		emit send_current_points_result(Cal_for_point, Cal_for_line, last_image);
		
		for (int cs = 0; cs < Cal_for_point.size(); cs++)
		{
			Cal_for_point[cs].clear();
		}
		for (int cs = 0; cs < Cal_for_line.size(); cs++)
		{
			Cal_for_line[cs].clear();
		}
		revi_thread->stop();
	}
	break;
	default:
	{

	}
		break;
	}
}
void DIC_Qrealtime_2d::set_file(QString Image_files, QStringList filterss, QString Image_file_lasts)
{
	Image_file = Image_files;
	filters = filterss;
	Image_file_last = Image_file_lasts;
}
void DIC_Qrealtime_2d::set_file_list(std::vector<QString> Image_file_serials)
{
	Image_file_serial = Image_file_serials;
}
void DIC_Qrealtime_2d::set_file_list_msdata(std::vector<size_t> Image_file_serial_points, std::vector<Image_Struct> Image_file_serial_structs)
{
	Image_file_serial_point = Image_file_serial_points;
	Image_file_serial_struct = Image_file_serial_structs;
}
void DIC_Qrealtime_2d::set_dic_param_list(DIC_Params Parm_for_Cals, DIC::Image2D* Ref_images, DIC::Image2D* cur_Is, DIC::Image2D_Result* result_refs, std::vector<PointIEx> alloc_maps)
{
	Parm_for_Cal = Parm_for_Cals;
	Ref_image = Ref_images;
	cur_I = cur_Is;
	alloc_map = alloc_maps;
	result_ref = new DIC::Image2D_Result();
	*result_ref = *result_refs;
}
void DIC_Qrealtime_2d::set_calrbration(int Calibration_numbers, Camera_params* Calibration_paramss)
{
	for (int ii = 0; ii < Calibration_numbers; ii++)
	{
		Calibration_params[ii] = Calibration_paramss[ii];
	}
}
void DIC_Qrealtime_2d::set_threads(ImageLoaderThread_camera* revi_threads)
{
	revi_thread = revi_threads;
}
void DIC_Qrealtime_2d::set_sind(std::vector<Sind_struct> sind_points_for_Cals)
{
	sind_points_for_Cal = sind_points_for_Cals;
}
void DIC_Qrealtime_2d::set_points_line(std::vector<PointIEx> point_cals, std::vector<PointIEx_MULTI> line_cals, std::vector<std::vector<PointIEx_MULTI_4>> line_all_cals)
{
	point_cal = point_cals;
	line_cal = line_cals;
	line_all_cal = line_all_cals;
}
void DIC_Qrealtime_2d::Stop()
{
	need_stop = true;
	if (result_now)
	{
		result_now->need_stop = true;
	}
}

//3d
DIC_Qrealtime_3d::DIC_Qrealtime_3d(QString save_paths, int View_numbers, int data_read_modes, int cal_modes, int cocurrent_numbers, bool need_saves)
{
	qRegisterMetaType<DIC::Image2D_Result>("DIC::Image2D_Result");
	qRegisterMetaType<DIC::Image3D_Result>("DIC::Image3D_Result");
	qRegisterMetaType<cv::Mat>("cv::Mat");
	qRegisterMetaType<std::vector<cv::Mat>>("std::vector<cv::Mat>");
	qRegisterMetaType<std::shared_ptr<unsigned char>>("std::shared_ptr<unsigned char>");
	qRegisterMetaType<std::vector<std::vector<Point_2D_struct_d>>>("std::vector<std::vector<Point_2D_struct_d>>");
	qRegisterMetaType<std::vector<std::vector<Point_2D_struct_line>>>("std::vector<std::vector<Point_2D_struct_line>>");
	qRegisterMetaType<std::vector<std::vector<std::vector<Point_2D_struct_line_all>>>>("std::vector<std::vector<std::vector<Point_2D_struct_line_all>>>");
	qRegisterMetaType<std::vector<std::vector<Point_3D_struct_d>>>("std::vector<std::vector<Point_3D_struct_d>>");
	qRegisterMetaType<std::vector<std::vector<Point_3D_struct_line>>>("std::vector<std::vector<Point_3D_struct_line>>");
	qRegisterMetaType<std::vector<std::vector<std::vector<Point_3D_struct_line_all>>>>("std::vector<std::vector<std::vector<Point_3D_struct_line_all>>>");

	cal_mode = cal_modes;
	need_save = need_saves;
	save_path = save_paths; 
	data_read_mode = data_read_modes;
	View_number = View_numbers;

	cocurrent_number = cocurrent_numbers;
}
DIC_Qrealtime_3d::~DIC_Qrealtime_3d()
{
	if (result_ref_3d != NULL)
	{
		delete result_ref_3d;
		result_ref_3d = NULL;
	}
}
void DIC_Qrealtime_3d::copybefore_3dresult(DIC::Image3D_Result* Before_mat, DIC::Image3D_Result* now_mat)
{
	tbb::parallel_for(tbb::blocked_range<int>(0, Before_mat->height),
		[&](const tbb::blocked_range<int>& range) {
			for (int ii = range.begin(); ii < range.end(); ++ii)
			{
				for (int jj = 0; jj < Before_mat->width; ++jj)
				{
					if (Before_mat->at_result_valid(ii, jj) && Before_mat->at_result(ii, jj).valid)
					{
						for (int ps = 0; ps < MAX_DIC_VIEW; ps++)
						{
							now_mat->at_result_befero(ii, jj).bef[ps].Displace_pixel = Before_mat->at_result(ii, jj).View[ps].Displace_pixel;
							now_mat->at_result_befero(ii, jj).bef[ps].dudp1 = Before_mat->at_result(ii, jj).View[ps].dudp1;
							now_mat->at_result_befero(ii, jj).bef[ps].dudp2 = Before_mat->at_result(ii, jj).View[ps].dudp2;
							now_mat->at_result_befero(ii, jj).bef[ps].dudp3 = Before_mat->at_result(ii, jj).View[ps].dudp3;
							now_mat->at_result_befero(ii, jj).bef[ps].dudp4 = Before_mat->at_result(ii, jj).View[ps].dudp4;
							now_mat->at_result_befero(ii, jj).bef[ps].dudp5 = Before_mat->at_result(ii, jj).View[ps].dudp5;
							now_mat->at_result_befero(ii, jj).bef[ps].dvdp1 = Before_mat->at_result(ii, jj).View[ps].dvdp1;
							now_mat->at_result_befero(ii, jj).bef[ps].dvdp2 = Before_mat->at_result(ii, jj).View[ps].dvdp2;
							now_mat->at_result_befero(ii, jj).bef[ps].dvdp3 = Before_mat->at_result(ii, jj).View[ps].dvdp3;
							now_mat->at_result_befero(ii, jj).bef[ps].dvdp4 = Before_mat->at_result(ii, jj).View[ps].dvdp4;
							now_mat->at_result_befero(ii, jj).bef[ps].dvdp5 = Before_mat->at_result(ii, jj).View[ps].dvdp5;
							now_mat->at_result_befero(ii, jj).bef[ps].valid = Before_mat->at_result(ii, jj).View[ps].valid;
						}
						now_mat->at_result_befero(ii, jj).valid = Before_mat->at_result(ii, jj).valid;
					}
					bool has_before = Before_mat->at_result_before_valid(ii, jj);
					if (has_before && Before_mat->at_result_befero(ii, jj).valid_d)
					{
						now_mat->at_result_befero(ii, jj).Cur_xyz = Before_mat->at_result_befero(ii, jj).Cur_xyz;
						now_mat->at_result_befero(ii, jj).valid_d = true;
					}
					if (has_before && Before_mat->at_result_befero(ii, jj).valid_n)
					{
						now_mat->at_result_befero(ii, jj).valid_n = true;
						now_mat->at_result_befero(ii, jj).valid_number = Before_mat->at_result_befero(ii, jj).valid_number;
						if (now_mat->at_result_befero(ii, jj).valid_number)
						{
							now_mat->at_result_befero(ii, jj).R = Before_mat->at_result_befero(ii, jj).R;
							now_mat->at_result_befero(ii, jj).T = Before_mat->at_result_befero(ii, jj).T;
						}
					}
				}
			}
		}
	);
}
void DIC_Qrealtime_3d::run()
{
	int cpu_thread_number = omp_get_num_procs();
	omp_set_num_threads(cpu_thread_number - Thread_for_show);
	std::vector<int> point_index;
	point_index.resize(point_cal.size());
	std::vector<std::array<int, 2>> linet_index;
	linet_index.resize(line_cal.size());

	long long time_zero = 0;

	std::vector<std::vector<Point_3D_struct_d>> Cal_for_point;
	Cal_for_point.resize(point_cal.size());
	std::vector<Point_3D_struct> ref_result;
	ref_result.resize(point_cal.size());
	std::vector<bool> exist_result;
	exist_result.resize(point_cal.size());
	for (int cs = 0; cs < exist_result.size(); cs++)
	{
		exist_result[cs] = false;
	}
	std::vector<std::vector<Point_3D_struct_line>> Cal_for_line;
	Cal_for_line.resize(line_cal.size());
	std::vector<Point_3D_struct_line> ref_result_line;
	ref_result_line.resize(line_cal.size());
	std::vector<double> ref_result_line_thetax;
	ref_result_line_thetax.resize(line_cal.size());
	std::vector<double> ref_result_line_theta_dx;
	ref_result_line_theta_dx.resize(line_cal.size());
	std::vector<double> ref_result_line_thetay;
	ref_result_line_thetay.resize(line_cal.size());
	std::vector<double> ref_result_line_theta_dy;
	ref_result_line_theta_dy.resize(line_cal.size());
	std::vector<double> ref_result_line_thetaz;
	ref_result_line_thetaz.resize(line_cal.size());
	std::vector<double> ref_result_line_theta_dz;
	ref_result_line_theta_dz.resize(line_cal.size());
	std::vector<bool> exist_result_line;
	exist_result_line.resize(line_cal.size());
	for (int cs = 0; cs < exist_result_line.size(); cs++)
	{
		exist_result_line[cs] = false;
	}
	for (int ii = 0; ii < point_cal.size(); ii++)
	{
		int index = -1;
		for (int jj = 0; jj < sind_points_for_Cal.size(); jj++)
		{
			if (point_cal[ii].x == sind_points_for_Cal[jj].pos.x && point_cal[ii].y == sind_points_for_Cal[jj].pos.y)
			{
				index = jj;
				break;
			}
		}
		point_index[ii] = index;
	}
	for (int ii = 0; ii < line_cal.size(); ii++)
	{
		for (int ps = 0; ps < 2; ps++)
		{
			int index = -1;
			for (int jj = 0; jj < sind_points_for_Cal.size(); jj++)
			{
				if (line_cal[ii].x[ps] == sind_points_for_Cal[jj].pos.x && line_cal[ii].y[ps] == sind_points_for_Cal[jj].pos.y)
				{
					index = jj;
					break;
				}
			}
			linet_index[ii][ps] = index;
		}
	}

	std::vector<std::vector<std::vector<Point_3D_struct_line_all>>> Cal_for_line_all;
	Cal_for_line_all.resize(line_all_cal.size());
	std::vector<std::vector<Point_3D_struct_line_all>> ref_result_line_all;
	ref_result_line_all.resize(line_all_cal.size());
	std::vector<bool> exist_result_line_all;
	exist_result_line_all.resize(line_all_cal.size());
	for (int cs = 0; cs < exist_result_line_all.size(); cs++)
	{
		exist_result_line_all[cs] = false;
	}

	std::vector<cv::Mat> last_image;
	last_image.resize(View_number);
	std::vector<Camera_params> Calibration_params_vec;
	for (int ii = 0; ii < View_number; ii++)
	{
		Calibration_params_vec.push_back(Calibration_params[ii]);
	}
	long long s1;
	bool has_used_s1 = true;
	switch (cal_mode)
	{
	case 0:
	{
		auto time_all_begin = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
		long long time_all_now_bf = time_all_begin;

		float e1_time_curr = 0;
		float e2_time_curr = 0;
		float e3_time_curr = 0;
		float icgn_time_curr = 0;
		int points_inline_curr = 0;

		float e1_time_curr_all = 0;
		float e2_time_curr_all = 0;
		float e3_time_curr_all = 0;
		float icgn_time_curr_all = 0;
		int points_inline_curr_all = 0;
		float speed_curr = 0;
		int cal_number = 0;
		ImageLoaderThread_multiview* loader = new ImageLoaderThread_multiview(Image_file_serial, View_number, data_read_mode, Image_file_serial_point, Image_file_serial_struct);
		loader->start();
		Save_3dThread* saver = new Save_3dThread(data_read_mode, View_number);
		saver->start();
		std::vector<DIC::Image2D*> cur_I_se(View_number);
		int cur_index;
		for (cur_index = 0; cur_index < Image_file_serial[0].size(); cur_index++)
		{
			if (need_stop)
			{
				loader->stop();
				break;
			}
			if (has_used_s1)
			{
				s1 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
				has_used_s1 = false;
			}
			auto imgData = loader->getCurrentImage();
			if (imgData.size() == 0)
			{
				cur_index--;
				continue;
			}
			bool read_all = true;
			for (int ii = 0; ii < View_number; ii++)
			{
				cur_I_se[ii] = &(imgData[ii]->image);
				if (!cur_I_se[ii]->load_valid_image)
				{
					read_all = false;
					break;
				}
				cur_I_se[ii]->copy_fftwplan(Ref_image);
			}
			if (!read_all)
			{
				continue;
			}
			if (cur_index == 0)
			{
				time_zero = imgData[0]->image.imag_info.camera_time;
			}
			float time_de = cur_index + 1;
			if (time_zero != -1 && imgData[0]->image.imag_info.real_time)
			{
				time_de = (float)(imgData[0]->image.imag_info.camera_time - time_zero) / 100000000.0;
			}
			has_used_s1 = true;
			if (!need_save)
			{
				delete result_now;
				result_now = NULL;
			}
			result_now = new DIC::Image3D_Result(Ref_image->eg_mat.cols(), Ref_image->eg_mat.rows());
			result_now->alloc_mem_result_and_before_vec(alloc_map);
			long long time_echo = 0;
			long long time_cos = 0;
			DIC::Image2D_Result result_2d_temp(result_ref_3d->width, result_ref_3d->height);
			result_2d_temp.alloc_mem_result_and_before_vec(alloc_map);
			copybefore_3dresult(result_ref_3d, result_now);
			auto e1 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s1;
			auto s2 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
			DIC::DIC_algorithm::calculation_3D_global(Ref_image,
				cur_I_se,
				Calibration_params_vec,
				View_number,
				sind_points_for_Cal,
				result_now,
				&result_2d_temp,
				Parm_for_Cal,
				cur_index == 0,
				&time_echo,
				&time_cos);
			for (int dicn = 0; dicn < View_number; dicn++)
			{
				last_image[dicn] = cur_I_se[dicn]->cv_mat;
			}
			long long time_all_now = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
			auto e2 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s2;
			auto s3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();

			result_ref_3d->quick_copy(*result_now);
			if (need_save)
			{
				while (saver->index_list.size() != 0)
				{
					msleep(1);
				}
				std::vector<QString> cur_files(View_number);
				for (int ii = 0; ii < View_number; ii++)
				{
					cur_files[ii] = QString::fromUtf8(cur_I_se[ii]->file_path);
				}
				std::vector<size_t> cur_points(View_number);
				for (int ii = 0; ii < View_number; ii++)
				{
					cur_points[ii] = data_read_mode == 2 ? cur_I_se[ii]->ms_point : 0;
				}
				std::vector<Image_Struct> cur_structs(View_number);
				for (int ii = 0; ii < View_number; ii++)
				{
					if (!imgData[0]->image.imag_info.real_time)
					{
						cur_I_se[ii]->imag_info.system_time = time_de;
					}
					else
					{
						cur_I_se[ii]->imag_info.system_time = imgData[0]->image.imag_info.system_time;
						cur_I_se[ii]->imag_info.camera_time = imgData[0]->image.imag_info.camera_time;
					}
					cur_structs[ii] = cur_I_se[ii]->imag_info;
				}
				saver->get_save_3d_result(save_path, cur_index, cur_files, result_now, Parm_for_Cal.interval
					, cur_points, cur_structs);
			}
			else
			{
				delete result_now;
			}
			for (int cs = 0; cs < point_cal.size(); cs++)
			{
				if (!exist_result[cs] && result_now->at_result_valid(point_cal[cs].x, point_cal[cs].y) && result_now->at_result(point_cal[cs].x, point_cal[cs].y).valid)
				{
					ref_result[cs] = result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz;
					exist_result[cs] = true;
				}
				if (result_now->at_result(point_cal[cs].x, point_cal[cs].y).valid)
				{
					auto P_TEMP = Point_3D_struct_d(result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.x
						, result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.y
						, result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.z
						, result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.x - ref_result[cs].x
						, result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.y - ref_result[cs].y
						, result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.z - ref_result[cs].z
						, sqrt((result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.x - ref_result[cs].x) * (result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.x - ref_result[cs].x)
							+ (result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.y - ref_result[cs].y) * (result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.y - ref_result[cs].y)
							+ (result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.z - ref_result[cs].z) * (result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.z - ref_result[cs].z))
						, -time_de);

					for (int dicn = 0; dicn < MAX_DIC_VIEW; dicn++)
					{
						P_TEMP.x_view[dicn] = result_now->at_result(point_cal[cs].x, point_cal[cs].y).View[dicn].Cur_pixel.x;
						P_TEMP.y_view[dicn] = result_now->at_result(point_cal[cs].x, point_cal[cs].y).View[dicn].Cur_pixel.y;
					}
					Cal_for_point[cs].push_back(P_TEMP);
				}
				else
				{
					Cal_for_point[cs].push_back(Point_3D_struct_d());
				}

			}
			for (int cs = 0; cs < line_cal.size(); cs++)
			{
				if (!exist_result_line[cs]
					&& result_now->at_result_valid(line_cal[cs].x[0], line_cal[cs].y[0]) && result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).valid
					&& result_now->at_result_valid(line_cal[cs].x[0], line_cal[cs].y[0]) && result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).valid)
				{

					double dx = result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).Cur_xyz.x - result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).Cur_xyz.x;
					double dy = result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).Cur_xyz.y - result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).Cur_xyz.y;
					double dz = result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).Cur_xyz.z - result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).Cur_xyz.z;

					double thetax = -atan2(dx, dy) * 180.0 / M_PI;
					double thetay = -atan2(dy, dz) * 180.0 / M_PI;
					double thetaz = -atan2(dx, dz) * 180.0 / M_PI;

					double length = sqrt(dx * dx + dy * dy + dz * dz);

					ref_result_line[cs].l = length;
					ref_result_line[cs].thetax = thetax;
					ref_result_line[cs].thetay = thetay;
					ref_result_line[cs].thetaz = thetaz;

					exist_result_line[cs] = true;
					ref_result_line_thetax[cs] = thetax;
					ref_result_line_theta_dx[cs] = 0;
					ref_result_line_thetax[cs] = thetay;
					ref_result_line_theta_dy[cs] = 0;
					ref_result_line_thetax[cs] = thetaz;
					ref_result_line_theta_dz[cs] = 0;
				}

				std::vector<float> index_x_for_re_vec[MAX_DIC_VIEW];
				std::vector<float> index_y_for_re_vec[MAX_DIC_VIEW];
				float l_for_re_vec;
				float dl_for_re_vec;
				float thetax_for_re_vec;
				float dthetax_for_re_vec;
				float thetay_for_re_vec;
				float dthetay_for_re_vec;
				float thetaz_for_re_vec;
				float dthetaz_for_re_vec;

				for (int ps = 0; ps < 2; ps++)
				{
					if (result_now->at_result_valid(line_cal[cs].x[ps], line_cal[cs].y[ps]) && result_now->at_result(line_cal[cs].x[ps], line_cal[cs].y[ps]).valid)
					{
						for (int dicn = 0; dicn < MAX_DIC_VIEW; dicn++)
						{
							index_x_for_re_vec[dicn].push_back(result_now->at_result(line_cal[cs].x[ps], line_cal[cs].y[ps]).View[dicn].Cur_pixel.x);
							index_y_for_re_vec[dicn].push_back(result_now->at_result(line_cal[cs].x[ps], line_cal[cs].y[ps]).View[dicn].Cur_pixel.y);
						}
					}
					else
					{
						for (int dicn = 0; dicn < MAX_DIC_VIEW; dicn++)
						{
							index_x_for_re_vec[dicn].push_back(NAN);
							index_y_for_re_vec[dicn].push_back(NAN);
						}
					}
				}
				if (result_now->at_result_valid(line_cal[cs].x[0], line_cal[cs].y[0]) && result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).valid
					&& result_now->at_result_valid(line_cal[cs].x[1], line_cal[cs].y[1]) && result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).valid)
				{
					double dx = result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).Cur_xyz.x - result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).Cur_xyz.x;
					double dy = result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).Cur_xyz.y - result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).Cur_xyz.y;
					double dz = result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).Cur_xyz.z - result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).Cur_xyz.z;

					double cur_thetax = -atan2(dx, dy) * 180.0 / M_PI;
					double cur_thetay = -atan2(dy, dz) * 180.0 / M_PI;
					double cur_thetaz = -atan2(dx, dz) * 180.0 / M_PI;
					double l_npw = sqrt(dx * dx + dy * dy + dz * dz);
					double dthetax = cur_thetax - ref_result_line_thetax[cs];
					double dthetay = cur_thetay - ref_result_line_thetay[cs];
					double dthetaz = cur_thetaz - ref_result_line_thetaz[cs];
					while (dthetax > 180) dthetax -= 360;
					while (dthetax < -180) dthetax += 360;
					dthetax += ref_result_line_theta_dx[cs];

					while (dthetay > 180) dthetay -= 360;
					while (dthetay < -180) dthetay += 360;
					dthetay += ref_result_line_theta_dy[cs];

					while (dthetaz > 180) dthetaz -= 360;
					while (dthetaz < -180) dthetaz += 360;
					dthetaz += ref_result_line_theta_dz[cs];
					l_for_re_vec = l_npw;
					dl_for_re_vec = (l_npw - ref_result_line[cs].l) / ref_result_line[cs].l;
					thetax_for_re_vec = ref_result_line[cs].thetax + dthetax;
					thetay_for_re_vec = ref_result_line[cs].thetay + dthetay;
					thetaz_for_re_vec = ref_result_line[cs].thetaz + dthetaz;
					dthetax_for_re_vec = dthetax;
					dthetay_for_re_vec = dthetay;
					dthetaz_for_re_vec = dthetaz;
				}
				else
				{
					float l_for_re_vec;
					float dl_for_re_vec;
					float thetax_for_re_vec;
					float dthetax_for_re_vec;
					float thetay_for_re_vec;
					float dthetay_for_re_vec;
					float thetaz_for_re_vec;
					float dthetaz_for_re_vec;
				}
				auto PL_TEMP = Point_3D_struct_line(l_for_re_vec, thetax_for_re_vec, thetay_for_re_vec, thetaz_for_re_vec
					, dl_for_re_vec, dthetax_for_re_vec, dthetay_for_re_vec, dthetaz_for_re_vec, -time_de);

				for (int ps = 0; ps < 2; ps++)
				{
					for (int dicn = 0; dicn < MAX_DIC_VIEW; dicn++)
					{
						PL_TEMP.index_x[ps][dicn] = index_x_for_re_vec[dicn][ps];
						PL_TEMP.index_y[ps][dicn] = index_y_for_re_vec[dicn][ps];
					}
				}
				Cal_for_line[cs].push_back(PL_TEMP);
			}
			for (int cs = 0; cs < line_all_cal.size(); cs++)
			{
				Cal_for_line_all[cs].push_back({});
				Cal_for_line_all[cs].back().resize(line_all_cal[cs].size());
				for (int ps = 0; ps < line_all_cal[cs].size(); ps++)
				{
					if (result_now->at_result_valid(line_all_cal[cs][ps].x[0], line_all_cal[cs][ps].y[0]) && result_now->at_result(line_all_cal[cs][ps].x[0], line_all_cal[cs][ps].y[0]).valid
						&& result_now->at_result_valid(line_all_cal[cs][ps].x[1], line_all_cal[cs][ps].y[1]) && result_now->at_result(line_all_cal[cs][ps].x[1], line_all_cal[cs][ps].y[1]).valid
						&& result_now->at_result_valid(line_all_cal[cs][ps].x[2], line_all_cal[cs][ps].y[2]) && result_now->at_result(line_all_cal[cs][ps].x[2], line_all_cal[cs][ps].y[2]).valid
						&& result_now->at_result_valid(line_all_cal[cs][ps].x[3], line_all_cal[cs][ps].y[3]) && result_now->at_result(line_all_cal[cs][ps].x[3], line_all_cal[cs][ps].y[3]).valid)
					{
						float dxcc = NAN, dycc = NAN, dzcc = NAN, dtcc = NAN;
						float xcc = result_now->at_result(line_all_cal[cs][ps].x[0], line_all_cal[cs][ps].y[0]).Cur_xyz.x * line_all_cal[cs][ps].coff[0]
							+ result_now->at_result(line_all_cal[cs][ps].x[1], line_all_cal[cs][ps].y[1]).Cur_xyz.x * line_all_cal[cs][ps].coff[1]
							+ result_now->at_result(line_all_cal[cs][ps].x[2], line_all_cal[cs][ps].y[2]).Cur_xyz.x * line_all_cal[cs][ps].coff[2]
							+ result_now->at_result(line_all_cal[cs][ps].x[3], line_all_cal[cs][ps].y[3]).Cur_xyz.x * line_all_cal[cs][ps].coff[3];
						float ycc = result_now->at_result(line_all_cal[cs][ps].x[0], line_all_cal[cs][ps].y[0]).Cur_xyz.y * line_all_cal[cs][ps].coff[0]
							+ result_now->at_result(line_all_cal[cs][ps].x[1], line_all_cal[cs][ps].y[1]).Cur_xyz.y * line_all_cal[cs][ps].coff[1]
							+ result_now->at_result(line_all_cal[cs][ps].x[2], line_all_cal[cs][ps].y[2]).Cur_xyz.y * line_all_cal[cs][ps].coff[2]
							+ result_now->at_result(line_all_cal[cs][ps].x[3], line_all_cal[cs][ps].y[3]).Cur_xyz.y * line_all_cal[cs][ps].coff[3];
						float zcc = result_now->at_result(line_all_cal[cs][ps].x[0], line_all_cal[cs][ps].y[0]).Cur_xyz.z * line_all_cal[cs][ps].coff[0]
							+ result_now->at_result(line_all_cal[cs][ps].x[1], line_all_cal[cs][ps].y[1]).Cur_xyz.z * line_all_cal[cs][ps].coff[1]
							+ result_now->at_result(line_all_cal[cs][ps].x[2], line_all_cal[cs][ps].y[2]).Cur_xyz.z * line_all_cal[cs][ps].coff[2]
							+ result_now->at_result(line_all_cal[cs][ps].x[3], line_all_cal[cs][ps].y[3]).Cur_xyz.z * line_all_cal[cs][ps].coff[3];
						if (exist_result_line_all[cs] && !isnan(ref_result_line_all[cs][ps].x) && !isnan(ref_result_line_all[cs][ps].y) && !isnan(ref_result_line_all[cs][ps].z))
						{
							dxcc = xcc - ref_result_line_all[cs][ps].x;
							dycc = ycc - ref_result_line_all[cs][ps].y;
							dzcc = zcc - ref_result_line_all[cs][ps].z;
							dtcc = sqrt(dxcc * dxcc + dycc * dycc + dzcc * dzcc);
						}
						else
						{
							dxcc = 0;
							dycc = 0;
							dzcc = 0;
							dtcc = 0;
						}
						Cal_for_line_all[cs].back()[ps] = (Point_3D_struct_line_all(xcc, ycc, zcc, dxcc, dycc, dzcc, dtcc, line_all_cal[cs][ps].l, -time_de));
						for (int dicn = 0; dicn < MAX_DIC_VIEW; dicn++)
						{
							Cal_for_line_all[cs].back()[ps].x_view[dicn] = 
								result_now->at_result(line_all_cal[cs][ps].x[0], line_all_cal[cs][ps].y[0]).View[dicn].Cur_pixel.x * line_all_cal[cs][ps].coff[0]
								+ result_now->at_result(line_all_cal[cs][ps].x[1], line_all_cal[cs][ps].y[1]).View[dicn].Cur_pixel.x * line_all_cal[cs][ps].coff[1]
								+ result_now->at_result(line_all_cal[cs][ps].x[2], line_all_cal[cs][ps].y[2]).View[dicn].Cur_pixel.x * line_all_cal[cs][ps].coff[2]
								+ result_now->at_result(line_all_cal[cs][ps].x[3], line_all_cal[cs][ps].y[3]).View[dicn].Cur_pixel.x * line_all_cal[cs][ps].coff[3];
							Cal_for_line_all[cs].back()[ps].y_view[dicn] =
								result_now->at_result(line_all_cal[cs][ps].x[0], line_all_cal[cs][ps].y[0]).View[dicn].Cur_pixel.y * line_all_cal[cs][ps].coff[0]
								+ result_now->at_result(line_all_cal[cs][ps].x[1], line_all_cal[cs][ps].y[1]).View[dicn].Cur_pixel.y * line_all_cal[cs][ps].coff[1]
								+ result_now->at_result(line_all_cal[cs][ps].x[2], line_all_cal[cs][ps].y[2]).View[dicn].Cur_pixel.y * line_all_cal[cs][ps].coff[2]
								+ result_now->at_result(line_all_cal[cs][ps].x[3], line_all_cal[cs][ps].y[3]).View[dicn].Cur_pixel.y * line_all_cal[cs][ps].coff[3];
						}
					}
					else
					{
						Cal_for_line_all[cs].back()[ps] = (Point_3D_struct_line_all(NAN, NAN, NAN, NAN, NAN, NAN, NAN, line_all_cal[cs][ps].l, -time_de));
					}
				}
				if (!exist_result_line_all[cs])
				{
					ref_result_line_all[cs] = Cal_for_line_all[cs].back();
					exist_result_line_all[cs] = true;
				}
			}
			auto e3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s3;
			speed_curr = ((float)(result_now->valid_points)) / (((float)(e1 + e2 + e3)) / 1000.0 / 1000.0) / 1000.0;
			e1_time_curr = e1;
			e2_time_curr = e2;
			e3_time_curr = e3;
			e1_time_curr_all += e1_time_curr;
			e2_time_curr_all += e2_time_curr;
			points_inline_curr = (result_now->valid_points);
			points_inline_curr_all += points_inline_curr;
			icgn_time_curr = time_cos;
			icgn_time_curr_all += icgn_time_curr;
			if ((time_all_now - time_all_now_bf) > 200 * 1000)
			{
				QString time_label;
				time_all_now_bf = time_all_now;
				long long diff = time_all_now - time_all_begin; // 时间差（毫秒）
				long long seconds = diff / 1000000; // 转换为秒

				long long hours = seconds / 3600;
				long long minutes = (seconds % 3600) / 60;
				long long secs = seconds % 60;

				if (hours > 0) {
					time_label = QString("%1h:%2m:%3s").arg(hours).arg(minutes, 2, 10, QChar('0')).arg(secs, 2, 10, QChar('0'));
				}
				else if (minutes > 0) {
					time_label = QString("%1m:%2s").arg(minutes).arg(secs, 2, 10, QChar('0'));
				}
				else {
					time_label = QString("%1s").arg(secs);
				}
				emit send_using_time(time_label);
				if (speed_curr > 1)
				{
					emit send_speed(QString::number(speed_curr, 'f', 1) + "Kpoi/second");
				}
				else
				{
					emit send_speed(QString::number(speed_curr * 1000, 'f', 1) + "poi/second");
				}
				e3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s3;
				e3_time_curr = e3;
				emit send_speed_inf(tr("Points Count:") + QString::number(points_inline_curr) + "\n"
					+ tr("Pre-Process(load data):") + QString::number((float)e1_time_curr / 1000, 'f', 2) + "ms\n"
					+ tr("All-Cal(Interp/Search/ICGN/Copy):") + QString::number((float)e2_time_curr / 1000, 'f', 2) + "ms\n"
					+ tr(":INCLUDING-ICGN:") + QString::number(icgn_time_curr) + "ms\n"
					+ tr("Save:") + QString::number((float)e3_time_curr / 1000, 'f', 2) + "ms");
				emit send_current_result_3d(cur_index, *result_ref_3d, Cal_for_line_all, last_image[0]);

				emit send_current_points_result_3d(Cal_for_point, Cal_for_line, last_image);
				
				for (int cs = 0; cs < Cal_for_point.size(); cs++)
				{
					Cal_for_point[cs].clear();
				}
				for (int cs = 0; cs < Cal_for_line.size(); cs++)
				{
					Cal_for_line[cs].clear();
				}
				for (int cs = 0; cs < Cal_for_line_all.size(); cs++)
				{
					Cal_for_line_all[cs].clear();
				}
			}
			e3_time_curr_all += e3_time_curr;
			cal_number++;
			loader->advance();
		}
		long long time_all_now = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
		QString time_label;
		time_all_now_bf = time_all_now;
		long long diff = time_all_now - time_all_begin; // 时间差（毫秒）
		long long seconds = diff / 1000000; // 转换为秒

		long long hours = seconds / 3600;
		long long minutes = (seconds % 3600) / 60;
		long long secs = seconds % 60;

		if (hours > 0) {
			time_label = QString("%1h:%2m:%3s").arg(hours).arg(minutes, 2, 10, QChar('0')).arg(secs, 2, 10, QChar('0'));
		}
		else if (minutes > 0) {
			time_label = QString("%1m:%2s").arg(minutes).arg(secs, 2, 10, QChar('0'));
		}
		else {
			time_label = QString("%1s").arg(secs);
		}
		speed_curr = (points_inline_curr_all) / (((float)(e1_time_curr_all + e2_time_curr_all + e3_time_curr_all)) / 1000.0 / 1000.0) / 1000.0;
		if (speed_curr > 1)
		{
			emit send_speed(QString::number(speed_curr, 'f', 1) + "Kpoi/second");
		}
		else
		{
			emit send_speed(QString::number(speed_curr * 1000, 'f', 1) + "poi/second");
		}
		emit send_using_time(time_label);
		points_inline_curr_all = (float)points_inline_curr_all / (float)cal_number;
		emit send_speed_inf(tr("Points Count:") + QString::number(points_inline_curr) + "\n"
			+ tr("Pre-Process(load data):") + QString::number((float)e1_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms\n"
			+ tr("All-Cal(Interp/Search/ICGN/Copy):") + QString::number((float)e2_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms\n"
			+ tr(":INCLUDING-ICGN:") + QString::number((float)icgn_time_curr_all / (float)cal_number, 'f', 1) + "ms\n"
			+ tr("Save:") + QString::number((float)e3_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms");
		emit send_current_points_result_3d(Cal_for_point, Cal_for_line, last_image);
		
		emit send_current_result_3d(cur_index - 1, *result_ref_3d, Cal_for_line_all, last_image[0]);
		for (int cs = 0; cs < Cal_for_point.size(); cs++)
		{
			Cal_for_point[cs].clear();
		}
		for (int cs = 0; cs < Cal_for_line.size(); cs++)
		{
			Cal_for_line[cs].clear();
		}
		for (int cs = 0; cs < Cal_for_line_all.size(); cs++)
		{
			Cal_for_line_all[cs].clear();
		}
		saver->need_stop = true;
		while (saver->isRunning())
		{
			msleep(1);
		}
		delete saver;
		loader->stop();
		while (loader->isRunning())
		{
			msleep(2);
		}
		delete loader;
	}
	break;
	case 1:
	{
		auto time_all_begin = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
		long long time_all_now_bf = time_all_begin;

		float e1_time_curr = 0;
		float e2_time_curr = 0;
		float e3_time_curr = 0;
		float icgn_time_curr = 0;
		int points_inline_curr = 0;

		float e1_time_curr_all = 0;
		float e2_time_curr_all = 0;
		float e3_time_curr_all = 0;
		float icgn_time_curr_all = 0;
		int points_inline_curr_all = 0;
		float speed_curr = 0;
		int cur_index = 1;
		int cal_number = 0;
		ImageLoaderThread_update_multiview* loader = new ImageLoaderThread_update_multiview(Image_file, data_read_mode, filters, Image_file_last, View_number);
		loader->start();
		Save_3dThread* saver = new Save_3dThread(data_read_mode, View_number);
		saver->start();
		std::vector<DIC::Image2D*> cur_I_se(View_number);

		while (1)
		{
			if (need_stop)
			{
				loader->stop();
				break;
			}
			if (has_used_s1)
			{
				s1 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
				has_used_s1 = false;
			}
			auto imgData = loader->getCurrentImage();
			if (imgData.size() == 0)
			{
				continue;
			}
			bool read_all = true;
			for (int ii = 0; ii < View_number; ii++)
			{
				cur_I_se[ii] = &(imgData[ii]->image);
				if (!cur_I_se[ii]->load_valid_image)
				{
					read_all = false;
					break;
				}
				cur_I_se[ii]->copy_fftwplan(Ref_image);
			}
			if (!read_all)
			{
				continue;
			}
			if (cur_index == 1)
			{
				time_zero = imgData[0]->image.imag_info.camera_time;
			}
			float time_de = cur_index;
			if (time_zero != -1 && imgData[0]->image.imag_info.real_time)
			{
				time_de = (float)(imgData[0]->image.imag_info.camera_time - time_zero) / 100000000.0;
			}
			has_used_s1 = true;
			if (!need_save)
			{
				delete result_now;
				result_now = NULL;
			}
			result_now = new DIC::Image3D_Result(Ref_image->eg_mat.cols(), Ref_image->eg_mat.rows());
			result_now->alloc_mem_result_and_before_vec(alloc_map);
			long long time_echo = 0;
			long long time_cos = 0;
			DIC::Image2D_Result result_2d_temp(result_ref_3d->width, result_ref_3d->height);
			result_2d_temp.alloc_mem_result_and_before_vec(alloc_map);
			copybefore_3dresult(result_ref_3d, result_now);
			auto e1 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s1;
			auto s2 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
			DIC::DIC_algorithm::calculation_3D_global(Ref_image,
				cur_I_se,
				Calibration_params_vec,
				View_number,
				sind_points_for_Cal,
				result_now,
				&result_2d_temp,
				Parm_for_Cal,
				cur_index == 1,
				&time_echo,
				&time_cos);
			for (int dicn = 0; dicn < View_number; dicn++)
			{
				last_image[dicn] = cur_I_se[dicn]->cv_mat;
			}
			long long time_all_now = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
			auto e2 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s2;
			auto s3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();

			result_ref_3d->quick_copy(*result_now);
			if (need_save)
			{
				while (saver->index_list.size() != 0)
				{
					msleep(1);
				}
				std::vector<QString> cur_files(View_number);
				for (int ii = 0; ii < View_number; ii++)
				{
					cur_files[ii] = QString::fromUtf8(cur_I_se[ii]->file_path);
				}
				std::vector<size_t> cur_points(View_number);
				for (int ii = 0; ii < View_number; ii++)
				{
					cur_points[ii] = data_read_mode == 2 ? cur_I_se[ii]->ms_point : 0;
				}
				std::vector<Image_Struct> cur_structs(View_number);
				for (int ii = 0; ii < View_number; ii++)
				{
					if (!imgData[0]->image.imag_info.real_time)
					{
						cur_I_se[ii]->imag_info.system_time = time_de;
					}
					else
					{
						cur_I_se[ii]->imag_info.system_time = imgData[0]->image.imag_info.system_time;
						cur_I_se[ii]->imag_info.camera_time = imgData[0]->image.imag_info.camera_time;
					}
					cur_structs[ii] = cur_I_se[ii]->imag_info;
				}

				saver->get_save_3d_result(save_path, cur_index, cur_files, result_now, Parm_for_Cal.interval
					, cur_points, cur_structs);
			}


			for (int cs = 0; cs < point_cal.size(); cs++)
			{
				if (!exist_result[cs] && result_now->at_result_valid(point_cal[cs].x, point_cal[cs].y) && result_now->at_result(point_cal[cs].x, point_cal[cs].y).valid)
				{
					ref_result[cs] = result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz;
					exist_result[cs] = true;
				}
				if (result_now->at_result(point_cal[cs].x, point_cal[cs].y).valid)
				{
					auto P_TEMP = Point_3D_struct_d(result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.x
						, result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.y
						, result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.z
						, result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.x - ref_result[cs].x
						, result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.y - ref_result[cs].y
						, result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.z - ref_result[cs].z
						, sqrt((result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.x - ref_result[cs].x) * (result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.x - ref_result[cs].x)
							+ (result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.y - ref_result[cs].y) * (result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.y - ref_result[cs].y)
							+ (result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.z - ref_result[cs].z) * (result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.z - ref_result[cs].z))
						, -time_de);

					for (int dicn = 0; dicn < MAX_DIC_VIEW; dicn++)
					{
						P_TEMP.x_view[dicn] = result_now->at_result(point_cal[cs].x, point_cal[cs].y).View[dicn].Cur_pixel.x;
						P_TEMP.y_view[dicn] = result_now->at_result(point_cal[cs].x, point_cal[cs].y).View[dicn].Cur_pixel.y;
					}
					Cal_for_point[cs].push_back(P_TEMP);
				}
				else
				{
					Cal_for_point[cs].push_back(Point_3D_struct_d());
				}

			}
			for (int cs = 0; cs < line_cal.size(); cs++)
			{

				if (!exist_result_line[cs]
					&& result_now->at_result_valid(line_cal[cs].x[0], line_cal[cs].y[0]) && result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).valid
					&& result_now->at_result_valid(line_cal[cs].x[0], line_cal[cs].y[0]) && result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).valid)
				{

					double dx = result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).Cur_xyz.x - result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).Cur_xyz.x;
					double dy = result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).Cur_xyz.y - result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).Cur_xyz.y;
					double dz = result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).Cur_xyz.z - result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).Cur_xyz.z;

					double thetax = -atan2(dx, dy) * 180.0 / M_PI;
					double thetay = -atan2(dy, dz) * 180.0 / M_PI;
					double thetaz = -atan2(dx, dz) * 180.0 / M_PI;

					double length = sqrt(dx * dx + dy * dy + dz * dz);

					ref_result_line[cs].l = length;
					ref_result_line[cs].thetax = thetax;
					ref_result_line[cs].thetay = thetay;
					ref_result_line[cs].thetaz = thetaz;

					exist_result_line[cs] = true;
					ref_result_line_thetax[cs] = thetax;
					ref_result_line_theta_dx[cs] = 0;
					ref_result_line_thetax[cs] = thetay;
					ref_result_line_theta_dy[cs] = 0;
					ref_result_line_thetax[cs] = thetaz;
					ref_result_line_theta_dz[cs] = 0;
				}

				std::vector<float> index_x_for_re_vec[MAX_DIC_VIEW];
				std::vector<float> index_y_for_re_vec[MAX_DIC_VIEW];
				float l_for_re_vec;
				float dl_for_re_vec;
				float thetax_for_re_vec;
				float dthetax_for_re_vec;
				float thetay_for_re_vec;
				float dthetay_for_re_vec;
				float thetaz_for_re_vec;
				float dthetaz_for_re_vec;

				for (int ps = 0; ps < 2; ps++)
				{
					if (result_now->at_result_valid(line_cal[cs].x[ps], line_cal[cs].y[ps]) && result_now->at_result(line_cal[cs].x[ps], line_cal[cs].y[ps]).valid)
					{
						for (int dicn = 0; dicn < MAX_DIC_VIEW; dicn++)
						{
							index_x_for_re_vec[dicn].push_back(result_now->at_result(line_cal[cs].x[ps], line_cal[cs].y[ps]).View[dicn].Cur_pixel.x);
							index_y_for_re_vec[dicn].push_back(result_now->at_result(line_cal[cs].x[ps], line_cal[cs].y[ps]).View[dicn].Cur_pixel.y);
						}
					}
					else
					{
						for (int dicn = 0; dicn < MAX_DIC_VIEW; dicn++)
						{
							index_x_for_re_vec[dicn].push_back(NAN);
							index_y_for_re_vec[dicn].push_back(NAN);
						}
					}
				}

				if (result_now->at_result_valid(line_cal[cs].x[0], line_cal[cs].y[0]) && result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).valid
					&& result_now->at_result_valid(line_cal[cs].x[1], line_cal[cs].y[1]) && result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).valid)
				{
					double dx = result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).Cur_xyz.x - result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).Cur_xyz.x;
					double dy = result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).Cur_xyz.y - result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).Cur_xyz.y;
					double dz = result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).Cur_xyz.z - result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).Cur_xyz.z;

					double cur_thetax = -atan2(dx, dy) * 180.0 / M_PI;
					double cur_thetay = -atan2(dy, dz) * 180.0 / M_PI;
					double cur_thetaz = -atan2(dx, dz) * 180.0 / M_PI;
					double l_npw = sqrt(dx * dx + dy * dy + dz * dz);
					double dthetax = cur_thetax - ref_result_line_thetax[cs];
					double dthetay = cur_thetay - ref_result_line_thetay[cs];
					double dthetaz = cur_thetaz - ref_result_line_thetaz[cs];
					while (dthetax > 180) dthetax -= 360;
					while (dthetax < -180) dthetax += 360;
					dthetax += ref_result_line_theta_dx[cs];

					while (dthetay > 180) dthetay -= 360;
					while (dthetay < -180) dthetay += 360;
					dthetay += ref_result_line_theta_dy[cs];

					while (dthetaz > 180) dthetaz -= 360;
					while (dthetaz < -180) dthetaz += 360;
					dthetaz += ref_result_line_theta_dz[cs];
					l_for_re_vec = l_npw;
					dl_for_re_vec = (l_npw - ref_result_line[cs].l) / ref_result_line[cs].l;
					thetax_for_re_vec = ref_result_line[cs].thetax + dthetax;
					thetay_for_re_vec = ref_result_line[cs].thetay + dthetay;
					thetaz_for_re_vec = ref_result_line[cs].thetaz + dthetaz;
					dthetax_for_re_vec = dthetax;
					dthetay_for_re_vec = dthetay;
					dthetaz_for_re_vec = dthetaz;
				}
				else
				{
					l_for_re_vec = NAN;
					dl_for_re_vec = NAN;
					thetax_for_re_vec = NAN;
					thetay_for_re_vec = NAN;
					thetaz_for_re_vec = NAN;
					dthetax_for_re_vec = NAN;
					dthetay_for_re_vec = NAN;
					dthetaz_for_re_vec = NAN;
				}
				auto PL_TEMP = Point_3D_struct_line(l_for_re_vec, thetax_for_re_vec, thetay_for_re_vec, thetaz_for_re_vec
					, dl_for_re_vec, dthetax_for_re_vec, dthetay_for_re_vec, dthetaz_for_re_vec, -time_de);

				for (int ps = 0; ps < 2; ps++)
				{
					for (int dicn = 0; dicn < MAX_DIC_VIEW; dicn++)
					{
						PL_TEMP.index_x[ps][dicn] = index_x_for_re_vec[dicn][ps];
						PL_TEMP.index_y[ps][dicn] = index_y_for_re_vec[dicn][ps];
					}
				}
				Cal_for_line[cs].push_back(PL_TEMP);
			}

			for (int cs = 0; cs < line_all_cal.size(); cs++)
			{
				Cal_for_line_all[cs].push_back({});
				Cal_for_line_all[cs].back().resize(line_all_cal[cs].size());
				for (int ps = 0; ps < line_all_cal[cs].size(); ps++)
				{
					if (result_now->at_result_valid(line_all_cal[cs][ps].x[0], line_all_cal[cs][ps].y[0]) && result_now->at_result(line_all_cal[cs][ps].x[0], line_all_cal[cs][ps].y[0]).valid
						&& result_now->at_result_valid(line_all_cal[cs][ps].x[1], line_all_cal[cs][ps].y[1]) && result_now->at_result(line_all_cal[cs][ps].x[1], line_all_cal[cs][ps].y[1]).valid
						&& result_now->at_result_valid(line_all_cal[cs][ps].x[2], line_all_cal[cs][ps].y[2]) && result_now->at_result(line_all_cal[cs][ps].x[2], line_all_cal[cs][ps].y[2]).valid
						&& result_now->at_result_valid(line_all_cal[cs][ps].x[3], line_all_cal[cs][ps].y[3]) && result_now->at_result(line_all_cal[cs][ps].x[3], line_all_cal[cs][ps].y[3]).valid)
					{
						float dxcc = NAN, dycc = NAN, dzcc = NAN, dtcc = NAN;
						float xcc = result_now->at_result(line_all_cal[cs][ps].x[0], line_all_cal[cs][ps].y[0]).Cur_xyz.x * line_all_cal[cs][ps].coff[0]
							+ result_now->at_result(line_all_cal[cs][ps].x[1], line_all_cal[cs][ps].y[1]).Cur_xyz.x * line_all_cal[cs][ps].coff[1]
							+ result_now->at_result(line_all_cal[cs][ps].x[2], line_all_cal[cs][ps].y[2]).Cur_xyz.x * line_all_cal[cs][ps].coff[2]
							+ result_now->at_result(line_all_cal[cs][ps].x[3], line_all_cal[cs][ps].y[3]).Cur_xyz.x * line_all_cal[cs][ps].coff[3];
						float ycc = result_now->at_result(line_all_cal[cs][ps].x[0], line_all_cal[cs][ps].y[0]).Cur_xyz.y * line_all_cal[cs][ps].coff[0]
							+ result_now->at_result(line_all_cal[cs][ps].x[1], line_all_cal[cs][ps].y[1]).Cur_xyz.y * line_all_cal[cs][ps].coff[1]
							+ result_now->at_result(line_all_cal[cs][ps].x[2], line_all_cal[cs][ps].y[2]).Cur_xyz.y * line_all_cal[cs][ps].coff[2]
							+ result_now->at_result(line_all_cal[cs][ps].x[3], line_all_cal[cs][ps].y[3]).Cur_xyz.y * line_all_cal[cs][ps].coff[3];
						float zcc = result_now->at_result(line_all_cal[cs][ps].x[0], line_all_cal[cs][ps].y[0]).Cur_xyz.z * line_all_cal[cs][ps].coff[0]
							+ result_now->at_result(line_all_cal[cs][ps].x[1], line_all_cal[cs][ps].y[1]).Cur_xyz.z * line_all_cal[cs][ps].coff[1]
							+ result_now->at_result(line_all_cal[cs][ps].x[2], line_all_cal[cs][ps].y[2]).Cur_xyz.z * line_all_cal[cs][ps].coff[2]
							+ result_now->at_result(line_all_cal[cs][ps].x[3], line_all_cal[cs][ps].y[3]).Cur_xyz.z * line_all_cal[cs][ps].coff[3];
						if (exist_result_line_all[cs] && !isnan(ref_result_line_all[cs][ps].x) && !isnan(ref_result_line_all[cs][ps].y) && !isnan(ref_result_line_all[cs][ps].z))
						{
							dxcc = xcc - ref_result_line_all[cs][ps].x;
							dycc = ycc - ref_result_line_all[cs][ps].y;
							dzcc = zcc - ref_result_line_all[cs][ps].z;
							dtcc = sqrt(dxcc * dxcc + dycc * dycc + dzcc * dzcc);
						}
						else
						{
							dxcc = 0;
							dycc = 0;
							dzcc = 0;
							dtcc = 0;
						}
						Cal_for_line_all[cs].back()[ps] = (Point_3D_struct_line_all(xcc, ycc, zcc, dxcc, dycc, dzcc, dtcc, line_all_cal[cs][ps].l, -time_de));
						for (int dicn = 0; dicn < MAX_DIC_VIEW; dicn++)
						{
							Cal_for_line_all[cs].back()[ps].x_view[dicn] =
								result_now->at_result(line_all_cal[cs][ps].x[0], line_all_cal[cs][ps].y[0]).View[dicn].Cur_pixel.x * line_all_cal[cs][ps].coff[0]
								+ result_now->at_result(line_all_cal[cs][ps].x[1], line_all_cal[cs][ps].y[1]).View[dicn].Cur_pixel.x * line_all_cal[cs][ps].coff[1]
								+ result_now->at_result(line_all_cal[cs][ps].x[2], line_all_cal[cs][ps].y[2]).View[dicn].Cur_pixel.x * line_all_cal[cs][ps].coff[2]
								+ result_now->at_result(line_all_cal[cs][ps].x[3], line_all_cal[cs][ps].y[3]).View[dicn].Cur_pixel.x * line_all_cal[cs][ps].coff[3];
							Cal_for_line_all[cs].back()[ps].y_view[dicn] =
								result_now->at_result(line_all_cal[cs][ps].x[0], line_all_cal[cs][ps].y[0]).View[dicn].Cur_pixel.y * line_all_cal[cs][ps].coff[0]
								+ result_now->at_result(line_all_cal[cs][ps].x[1], line_all_cal[cs][ps].y[1]).View[dicn].Cur_pixel.y * line_all_cal[cs][ps].coff[1]
								+ result_now->at_result(line_all_cal[cs][ps].x[2], line_all_cal[cs][ps].y[2]).View[dicn].Cur_pixel.y * line_all_cal[cs][ps].coff[2]
								+ result_now->at_result(line_all_cal[cs][ps].x[3], line_all_cal[cs][ps].y[3]).View[dicn].Cur_pixel.y * line_all_cal[cs][ps].coff[3];
						}
					}
					else
					{
						Cal_for_line_all[cs].back()[ps] = (Point_3D_struct_line_all(NAN, NAN, NAN, NAN, NAN, NAN, NAN, line_all_cal[cs][ps].l, -time_de));
					}
				}
				if (!exist_result_line_all[cs])
				{
					ref_result_line_all[cs] = Cal_for_line_all[cs].back();
					exist_result_line_all[cs] = true;
				}
			}

			auto e3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s3;
			speed_curr = ((float)(result_now->valid_points)) / (((float)(e1 + e2 + e3)) / 1000.0 / 1000.0) / 1000.0;
			e1_time_curr = e1;
			e2_time_curr = e2;
			e3_time_curr = e3;
			e1_time_curr_all += e1_time_curr;
			e2_time_curr_all += e2_time_curr;
			points_inline_curr = (result_now->valid_points);
			points_inline_curr_all += points_inline_curr;
			icgn_time_curr = time_cos;
			icgn_time_curr_all += icgn_time_curr;
			if ((time_all_now - time_all_now_bf) > 200 * 1000)
			{
				QString time_label;
				time_all_now_bf = time_all_now;
				long long diff = time_all_now - time_all_begin; // 时间差（毫秒）
				long long seconds = diff / 1000000; // 转换为秒

				long long hours = seconds / 3600;
				long long minutes = (seconds % 3600) / 60;
				long long secs = seconds % 60;

				if (hours > 0) {
					time_label = QString("%1h:%2m:%3s").arg(hours).arg(minutes, 2, 10, QChar('0')).arg(secs, 2, 10, QChar('0'));
				}
				else if (minutes > 0) {
					time_label = QString("%1m:%2s").arg(minutes).arg(secs, 2, 10, QChar('0'));
				}
				else {
					time_label = QString("%1s").arg(secs);
				}
				emit send_using_time(time_label);
				if (speed_curr > 1)
				{
					emit send_speed(QString::number(speed_curr, 'f', 1) + "Kpoi/second");
				}
				else
				{
					emit send_speed(QString::number(speed_curr * 1000, 'f', 1) + "poi/second");
				}
				e3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s3;
				e3_time_curr = e3;
				emit send_speed_inf(tr("Points Count:") + QString::number(points_inline_curr) + "\n"
					+ tr("Pre-Process(load data):") + QString::number((float)e1_time_curr / 1000, 'f', 2) + "ms\n"
					+ tr("All-Cal(Interp/Search/ICGN/Copy):") + QString::number((float)e2_time_curr / 1000, 'f', 2) + "ms\n"
					+ tr(":INCLUDING-ICGN:") + QString::number(icgn_time_curr) + "ms\n"
					+ tr("Save:") + QString::number((float)e3_time_curr / 1000, 'f', 2) + "ms");
				emit send_current_result_3d(cur_index, *result_ref_3d, Cal_for_line_all, last_image[0]);
				emit send_current_points_result_3d(Cal_for_point, Cal_for_line, last_image);
				
				for (int cs = 0; cs < Cal_for_point.size(); cs++)
				{
					Cal_for_point[cs].clear();
				}
				for (int cs = 0; cs < Cal_for_line.size(); cs++)
				{
					Cal_for_line[cs].clear();
				}
				for (int cs = 0; cs < Cal_for_line_all.size(); cs++)
				{
					Cal_for_line_all[cs].clear();
				}
			}
			e3_time_curr_all += e3_time_curr;
			cal_number++;
			loader->advance();
			cur_index++;
		}
		long long time_all_now = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
		QString time_label;
		time_all_now_bf = time_all_now;
		long long diff = time_all_now - time_all_begin; // 时间差（毫秒）
		long long seconds = diff / 1000000; // 转换为秒

		long long hours = seconds / 3600;
		long long minutes = (seconds % 3600) / 60;
		long long secs = seconds % 60;

		if (hours > 0) {
			time_label = QString("%1h:%2m:%3s").arg(hours).arg(minutes, 2, 10, QChar('0')).arg(secs, 2, 10, QChar('0'));
		}
		else if (minutes > 0) {
			time_label = QString("%1m:%2s").arg(minutes).arg(secs, 2, 10, QChar('0'));
		}
		else {
			time_label = QString("%1s").arg(secs);
		}
		speed_curr = (points_inline_curr_all) / (((float)(e1_time_curr_all + e2_time_curr_all + e3_time_curr_all)) / 1000.0 / 1000.0) / 1000.0;
		if (speed_curr > 1)
		{
			emit send_speed(QString::number(speed_curr, 'f', 1) + "Kpoi/second");
		}
		else
		{
			emit send_speed(QString::number(speed_curr * 1000, 'f', 1) + "poi/second");
		}
		emit send_using_time(time_label);
		points_inline_curr_all = (float)points_inline_curr_all / (float)cal_number;
		emit send_speed_inf(tr("Points Count:") + QString::number(points_inline_curr) + "\n"
			+ tr("Pre-Process(load data):") + QString::number((float)e1_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms\n"
			+ tr("All-Cal(Interp/Search/ICGN/Copy):") + QString::number((float)e2_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms\n"
			+ tr(":INCLUDING-ICGN:") + QString::number((float)icgn_time_curr_all / (float)cal_number, 'f', 1) + "ms\n"
			+ tr("Save:") + QString::number((float)e3_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms");
		emit send_current_points_result_3d(Cal_for_point, Cal_for_line, last_image);
		
		emit send_current_result_3d(cur_index - 1, *result_ref_3d, Cal_for_line_all, last_image[0]);
		for (int cs = 0; cs < Cal_for_point.size(); cs++)
		{
			Cal_for_point[cs].clear();
		}
		for (int cs = 0; cs < Cal_for_line.size(); cs++)
		{
			Cal_for_line[cs].clear();
		}
		for (int cs = 0; cs < Cal_for_line_all.size(); cs++)
		{
			Cal_for_line_all[cs].clear();
		}
		saver->need_stop = true;
		while (saver->isRunning())
		{
			msleep(1);
		}
		delete saver;
		loader->stop();
		while (loader->isRunning())
		{
			msleep(2);
		}
		delete loader;
	}
	break;
	case 2:
	{

		if (revi_thread == nullptr)
		{
			break;
		}
		auto time_all_begin = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
		long long time_all_now_bf = time_all_begin;

		float e1_time_curr = 0;
		float e2_time_curr = 0;
		float e3_time_curr = 0;
		float icgn_time_curr = 0;
		int points_inline_curr = 0;

		float e1_time_curr_all = 0;
		float e2_time_curr_all = 0;
		float e3_time_curr_all = 0;
		float icgn_time_curr_all = 0;
		int points_inline_curr_all = 0;
		float speed_curr = 0;
		int cur_index = 1;
		int cal_number = 0;
		Save_3dThread* saver = new Save_3dThread(data_read_mode, View_number);
		saver->start();
		std::vector<DIC::Image2D*> cur_I_se(View_number);

		while (1)
		{
			if (need_stop)
			{
				revi_thread->stop();
				break;
			}
			if (has_used_s1)
			{
				s1 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
				has_used_s1 = false;
			}
			auto imgData = revi_thread->getCurrentImage_all_once();
			if (imgData.size() == 0)
			{
				continue;
			}
			bool read_all = true;
			for (int ii = 0; ii < View_number; ii++)
			{
				cur_I_se[ii] = &(imgData[ii]->image);
				if (!cur_I_se[ii]->load_valid_image)
				{
					read_all = false;
					break;
				}
				cur_I_se[ii]->copy_fftwplan(Ref_image);
			}
			if (!read_all)
			{
				continue;
			}
			has_used_s1 = true;
			if (!need_save)
			{
				delete result_now;
				result_now = NULL;
			}
			if (cal_number == 0)
			{
				revi_thread->re_set_rate();
				time_zero = imgData[0]->time;
			}
			result_now = new DIC::Image3D_Result(Ref_image->eg_mat.cols(), Ref_image->eg_mat.rows());
			result_now->alloc_mem_result_and_before_vec(alloc_map);
			long long time_echo = 0;
			long long time_cos = 0;
			DIC::Image2D_Result result_2d_temp(result_ref_3d->width, result_ref_3d->height);
			result_2d_temp.alloc_mem_result_and_before_vec(alloc_map);
			copybefore_3dresult(result_ref_3d, result_now);
			auto e1 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s1;
			auto s2 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
			DIC::DIC_algorithm::calculation_3D_global(Ref_image,
				cur_I_se,
				Calibration_params_vec,
				View_number,
				sind_points_for_Cal,
				result_now,
				&result_2d_temp,
				Parm_for_Cal,
				cur_index == 1,
				&time_echo,
				&time_cos);
			for (int dicn = 0; dicn < View_number; dicn++)
			{
				last_image[dicn] = cur_I_se[dicn]->cv_mat;
			}
			long long time_all_now = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
			auto e2 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s2;
			auto s3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();

			cur_I_se[0]->file_path =std::string(QString::number(cal_number).toUtf8());
			result_ref_3d->quick_copy(*result_now);
			if (need_save)
			{
				while (saver->index_list.size() != 0)
				{
					msleep(1);
				}
				std::vector<QString> cur_files(View_number);
				for (int ii = 0; ii < View_number; ii++)
				{
					cur_files[ii] = QString::fromUtf8(cur_I_se[ii]->file_path);
				}
				std::vector<size_t> cur_points(View_number);
				for (int ii = 0; ii < View_number; ii++)
				{
					cur_points[ii] = data_read_mode == 2 ? cur_I_se[ii]->ms_point : 0;
				}
				std::vector<Image_Struct> cur_structs(View_number);
				for (int ii = 0; ii < View_number; ii++)
				{
					cur_I_se[ii]->imag_info.system_time = imgData[0]->time - time_zero;
					cur_structs[ii] = cur_I_se[ii]->imag_info;
				}

				saver->get_save_3d_result(save_path, cur_index, cur_files, result_now, Parm_for_Cal.interval
					, cur_points, cur_structs);
			}


			for (int cs = 0; cs < point_cal.size(); cs++)
			{
				if (!exist_result[cs] && result_now->at_result_valid(point_cal[cs].x, point_cal[cs].y) && result_now->at_result(point_cal[cs].x, point_cal[cs].y).valid)
				{
					ref_result[cs] = result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz;
					exist_result[cs] = true;
				}
				if (result_now->at_result(point_cal[cs].x, point_cal[cs].y).valid)
				{
					auto P_TEMP = Point_3D_struct_d(result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.x
						, result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.y
						, result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.z
						, result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.x - ref_result[cs].x
						, result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.y - ref_result[cs].y
						, result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.z - ref_result[cs].z
						, sqrt((result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.x - ref_result[cs].x) * (result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.x - ref_result[cs].x)
							+ (result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.y - ref_result[cs].y) * (result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.y - ref_result[cs].y)
							+ (result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.z - ref_result[cs].z) * (result_now->at_result(point_cal[cs].x, point_cal[cs].y).Cur_xyz.z - ref_result[cs].z))
						, ((float)imgData[0]->time - (float)time_zero) / 100000000.0);

					for (int dicn = 0; dicn < MAX_DIC_VIEW; dicn++)
					{
						P_TEMP.x_view[dicn] = result_now->at_result(point_cal[cs].x, point_cal[cs].y).View[dicn].Cur_pixel.x;
						P_TEMP.y_view[dicn] = result_now->at_result(point_cal[cs].x, point_cal[cs].y).View[dicn].Cur_pixel.y;
					}
					Cal_for_point[cs].push_back(P_TEMP);
				}
				else
				{
					Cal_for_point[cs].push_back(Point_3D_struct_d());
				}

			}
			for (int cs = 0; cs < line_cal.size(); cs++)
			{
				if (!exist_result_line[cs]
					&& result_now->at_result_valid(line_cal[cs].x[0], line_cal[cs].y[0]) && result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).valid
					&& result_now->at_result_valid(line_cal[cs].x[0], line_cal[cs].y[0]) && result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).valid)
				{

					double dx = result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).Cur_xyz.x - result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).Cur_xyz.x;
					double dy = result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).Cur_xyz.y - result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).Cur_xyz.y;
					double dz = result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).Cur_xyz.z - result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).Cur_xyz.z;

					double thetax = -atan2(dx, dy) * 180.0 / M_PI;
					double thetay = -atan2(dy, dz) * 180.0 / M_PI;
					double thetaz = -atan2(dx, dz) * 180.0 / M_PI;

					double length = sqrt(dx * dx + dy * dy + dz * dz);

					ref_result_line[cs].l = length;
					ref_result_line[cs].thetax = thetax;
					ref_result_line[cs].thetay = thetay;
					ref_result_line[cs].thetaz = thetaz;

					exist_result_line[cs] = true;
					ref_result_line_thetax[cs] = thetax;
					ref_result_line_theta_dx[cs] = 0;
					ref_result_line_thetax[cs] = thetay;
					ref_result_line_theta_dy[cs] = 0;
					ref_result_line_thetax[cs] = thetaz;
					ref_result_line_theta_dz[cs] = 0;
				}

				std::vector<float> index_x_for_re_vec[MAX_DIC_VIEW];
				std::vector<float> index_y_for_re_vec[MAX_DIC_VIEW];
				float l_for_re_vec;
				float dl_for_re_vec;
				float thetax_for_re_vec;
				float dthetax_for_re_vec;
				float thetay_for_re_vec;
				float dthetay_for_re_vec;
				float thetaz_for_re_vec;
				float dthetaz_for_re_vec;

				for (int ps = 0; ps < 2; ps++)
				{
					if (result_now->at_result_valid(line_cal[cs].x[ps], line_cal[cs].y[ps]) && result_now->at_result(line_cal[cs].x[ps], line_cal[cs].y[ps]).valid)
					{
						for (int dicn = 0; dicn < MAX_DIC_VIEW; dicn++)
						{
							index_x_for_re_vec[dicn].push_back(result_now->at_result(line_cal[cs].x[ps], line_cal[cs].y[ps]).View[dicn].Cur_pixel.x);
							index_y_for_re_vec[dicn].push_back(result_now->at_result(line_cal[cs].x[ps], line_cal[cs].y[ps]).View[dicn].Cur_pixel.y);
						}
					}
					else
					{
						for (int dicn = 0; dicn < MAX_DIC_VIEW; dicn++)
						{
							index_x_for_re_vec[dicn].push_back(NAN);
							index_y_for_re_vec[dicn].push_back(NAN);
						}
					}
				}

				if (result_now->at_result_valid(line_cal[cs].x[0], line_cal[cs].y[0]) && result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).valid
					&& result_now->at_result_valid(line_cal[cs].x[1], line_cal[cs].y[1]) && result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).valid)
				{
					double dx = result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).Cur_xyz.x - result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).Cur_xyz.x;
					double dy = result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).Cur_xyz.y - result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).Cur_xyz.y;
					double dz = result_now->at_result(line_cal[cs].x[1], line_cal[cs].y[1]).Cur_xyz.z - result_now->at_result(line_cal[cs].x[0], line_cal[cs].y[0]).Cur_xyz.z;

					double cur_thetax = -atan2(dx, dy) * 180.0 / M_PI;
					double cur_thetay = -atan2(dy, dz) * 180.0 / M_PI;
					double cur_thetaz = -atan2(dx, dz) * 180.0 / M_PI;
					double l_npw = sqrt(dx * dx + dy * dy + dz * dz);
					double dthetax = cur_thetax - ref_result_line_thetax[cs];
					double dthetay = cur_thetay - ref_result_line_thetay[cs];
					double dthetaz = cur_thetaz - ref_result_line_thetaz[cs];
					while (dthetax > 180) dthetax -= 360;
					while (dthetax < -180) dthetax += 360;
					dthetax += ref_result_line_theta_dx[cs];

					while (dthetay > 180) dthetay -= 360;
					while (dthetay < -180) dthetay += 360;
					dthetay += ref_result_line_theta_dy[cs];

					while (dthetaz > 180) dthetaz -= 360;
					while (dthetaz < -180) dthetaz += 360;
					dthetaz += ref_result_line_theta_dz[cs];
					l_for_re_vec = l_npw;
					dl_for_re_vec = (l_npw - ref_result_line[cs].l) / ref_result_line[cs].l;
					thetax_for_re_vec = ref_result_line[cs].thetax + dthetax;
					thetay_for_re_vec = ref_result_line[cs].thetay + dthetay;
					thetaz_for_re_vec = ref_result_line[cs].thetaz + dthetaz;
					dthetax_for_re_vec = dthetax;
					dthetay_for_re_vec = dthetay;
					dthetaz_for_re_vec = dthetaz;
				}
				else
				{
					l_for_re_vec = NAN;
					dl_for_re_vec = NAN;
					thetax_for_re_vec = NAN;
					thetay_for_re_vec = NAN;
					thetaz_for_re_vec = NAN;
					dthetax_for_re_vec = NAN;
					dthetay_for_re_vec = NAN;
					dthetaz_for_re_vec = NAN;
				}
				auto PL_TEMP = Point_3D_struct_line(l_for_re_vec, thetax_for_re_vec, thetay_for_re_vec, thetaz_for_re_vec
					, dl_for_re_vec, dthetax_for_re_vec, dthetay_for_re_vec, dthetaz_for_re_vec, ((float)imgData[0]->time - (float)time_zero) / 100000000.0);

				for (int ps = 0; ps < 2; ps++)
				{
					for (int dicn = 0; dicn < MAX_DIC_VIEW; dicn++)
					{
						PL_TEMP.index_x[ps][dicn] = index_x_for_re_vec[dicn][ps];
						PL_TEMP.index_y[ps][dicn] = index_y_for_re_vec[dicn][ps];
					}
				}
				Cal_for_line[cs].push_back(PL_TEMP);
			}

			for (int cs = 0; cs < line_all_cal.size(); cs++)
			{
				Cal_for_line_all[cs].push_back({});
				Cal_for_line_all[cs].back().resize(line_all_cal[cs].size());
				for (int ps = 0; ps < line_all_cal[cs].size(); ps++)
				{
					if (result_now->at_result_valid(line_all_cal[cs][ps].x[0], line_all_cal[cs][ps].y[0]) && result_now->at_result(line_all_cal[cs][ps].x[0], line_all_cal[cs][ps].y[0]).valid
						&& result_now->at_result_valid(line_all_cal[cs][ps].x[1], line_all_cal[cs][ps].y[1]) && result_now->at_result(line_all_cal[cs][ps].x[1], line_all_cal[cs][ps].y[1]).valid
						&& result_now->at_result_valid(line_all_cal[cs][ps].x[2], line_all_cal[cs][ps].y[2]) && result_now->at_result(line_all_cal[cs][ps].x[2], line_all_cal[cs][ps].y[2]).valid
						&& result_now->at_result_valid(line_all_cal[cs][ps].x[3], line_all_cal[cs][ps].y[3]) && result_now->at_result(line_all_cal[cs][ps].x[3], line_all_cal[cs][ps].y[3]).valid)
					{
						float dxcc = NAN, dycc = NAN, dzcc = NAN, dtcc = NAN;
						float xcc = result_now->at_result(line_all_cal[cs][ps].x[0], line_all_cal[cs][ps].y[0]).Cur_xyz.x * line_all_cal[cs][ps].coff[0]
							+ result_now->at_result(line_all_cal[cs][ps].x[1], line_all_cal[cs][ps].y[1]).Cur_xyz.x * line_all_cal[cs][ps].coff[1]
							+ result_now->at_result(line_all_cal[cs][ps].x[2], line_all_cal[cs][ps].y[2]).Cur_xyz.x * line_all_cal[cs][ps].coff[2]
							+ result_now->at_result(line_all_cal[cs][ps].x[3], line_all_cal[cs][ps].y[3]).Cur_xyz.x * line_all_cal[cs][ps].coff[3];
						float ycc = result_now->at_result(line_all_cal[cs][ps].x[0], line_all_cal[cs][ps].y[0]).Cur_xyz.y * line_all_cal[cs][ps].coff[0]
							+ result_now->at_result(line_all_cal[cs][ps].x[1], line_all_cal[cs][ps].y[1]).Cur_xyz.y * line_all_cal[cs][ps].coff[1]
							+ result_now->at_result(line_all_cal[cs][ps].x[2], line_all_cal[cs][ps].y[2]).Cur_xyz.y * line_all_cal[cs][ps].coff[2]
							+ result_now->at_result(line_all_cal[cs][ps].x[3], line_all_cal[cs][ps].y[3]).Cur_xyz.y * line_all_cal[cs][ps].coff[3];
						float zcc = result_now->at_result(line_all_cal[cs][ps].x[0], line_all_cal[cs][ps].y[0]).Cur_xyz.z * line_all_cal[cs][ps].coff[0]
							+ result_now->at_result(line_all_cal[cs][ps].x[1], line_all_cal[cs][ps].y[1]).Cur_xyz.z * line_all_cal[cs][ps].coff[1]
							+ result_now->at_result(line_all_cal[cs][ps].x[2], line_all_cal[cs][ps].y[2]).Cur_xyz.z * line_all_cal[cs][ps].coff[2]
							+ result_now->at_result(line_all_cal[cs][ps].x[3], line_all_cal[cs][ps].y[3]).Cur_xyz.z * line_all_cal[cs][ps].coff[3];
						if (exist_result_line_all[cs] && !isnan(ref_result_line_all[cs][ps].x) && !isnan(ref_result_line_all[cs][ps].y) && !isnan(ref_result_line_all[cs][ps].z))
						{
							dxcc = xcc - ref_result_line_all[cs][ps].x;
							dycc = ycc - ref_result_line_all[cs][ps].y;
							dzcc = zcc - ref_result_line_all[cs][ps].z;
							dtcc = sqrt(dxcc * dxcc + dycc * dycc + dzcc * dzcc);
						}
						else
						{
							dxcc = 0;
							dycc = 0;
							dzcc = 0;
							dtcc = 0;
						}
						Cal_for_line_all[cs].back()[ps] = (Point_3D_struct_line_all(xcc, ycc, zcc, dxcc, dycc, dzcc, dtcc, line_all_cal[cs][ps].l, ((float)imgData[0]->time - (float)time_zero) / 100000000.0));
						for (int dicn = 0; dicn < MAX_DIC_VIEW; dicn++)
						{
							Cal_for_line_all[cs].back()[ps].x_view[dicn] =
								result_now->at_result(line_all_cal[cs][ps].x[0], line_all_cal[cs][ps].y[0]).View[dicn].Cur_pixel.x * line_all_cal[cs][ps].coff[0]
								+ result_now->at_result(line_all_cal[cs][ps].x[1], line_all_cal[cs][ps].y[1]).View[dicn].Cur_pixel.x * line_all_cal[cs][ps].coff[1]
								+ result_now->at_result(line_all_cal[cs][ps].x[2], line_all_cal[cs][ps].y[2]).View[dicn].Cur_pixel.x * line_all_cal[cs][ps].coff[2]
								+ result_now->at_result(line_all_cal[cs][ps].x[3], line_all_cal[cs][ps].y[3]).View[dicn].Cur_pixel.x * line_all_cal[cs][ps].coff[3];
							Cal_for_line_all[cs].back()[ps].y_view[dicn] =
								result_now->at_result(line_all_cal[cs][ps].x[0], line_all_cal[cs][ps].y[0]).View[dicn].Cur_pixel.y * line_all_cal[cs][ps].coff[0]
								+ result_now->at_result(line_all_cal[cs][ps].x[1], line_all_cal[cs][ps].y[1]).View[dicn].Cur_pixel.y * line_all_cal[cs][ps].coff[1]
								+ result_now->at_result(line_all_cal[cs][ps].x[2], line_all_cal[cs][ps].y[2]).View[dicn].Cur_pixel.y * line_all_cal[cs][ps].coff[2]
								+ result_now->at_result(line_all_cal[cs][ps].x[3], line_all_cal[cs][ps].y[3]).View[dicn].Cur_pixel.y * line_all_cal[cs][ps].coff[3];
						}
					}
					else
					{
						Cal_for_line_all[cs].back()[ps] = (Point_3D_struct_line_all(NAN, NAN, NAN, NAN, NAN, NAN, NAN, line_all_cal[cs][ps].l, ((float)imgData[0]->time - (float)time_zero) / 100000000.0));
					}
				}
				if (!exist_result_line_all[cs])
				{
					ref_result_line_all[cs] = Cal_for_line_all[cs].back();
					exist_result_line_all[cs] = true;
				}
			}

			auto e3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s3;
			speed_curr = ((float)(result_now->valid_points)) / (((float)(e1 + e2 + e3)) / 1000.0 / 1000.0) / 1000.0;
			e1_time_curr = e1;
			e2_time_curr = e2;
			e3_time_curr = e3;
			e1_time_curr_all += e1_time_curr;
			e2_time_curr_all += e2_time_curr;
			points_inline_curr = (result_now->valid_points);
			points_inline_curr_all += points_inline_curr;
			icgn_time_curr = time_cos;
			icgn_time_curr_all += icgn_time_curr;
			if ((time_all_now - time_all_now_bf) > 200 * 1000)
			{
				QString time_label;
				time_all_now_bf = time_all_now;
				long long diff = time_all_now - time_all_begin; // 时间差（毫秒）
				long long seconds = diff / 1000000; // 转换为秒

				long long hours = seconds / 3600;
				long long minutes = (seconds % 3600) / 60;
				long long secs = seconds % 60;

				if (hours > 0) {
					time_label = QString("%1h:%2m:%3s").arg(hours).arg(minutes, 2, 10, QChar('0')).arg(secs, 2, 10, QChar('0'));
				}
				else if (minutes > 0) {
					time_label = QString("%1m:%2s").arg(minutes).arg(secs, 2, 10, QChar('0'));
				}
				else {
					time_label = QString("%1s").arg(secs);
				}
				emit send_using_time(time_label);
				if (speed_curr > 1)
				{
					emit send_speed(QString::number(speed_curr, 'f', 1) + "Kpoi/second");
				}
				else
				{
					emit send_speed(QString::number(speed_curr * 1000, 'f', 1) + "poi/second");
				}
				e3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s3;
				e3_time_curr = e3;
				emit send_speed_inf(tr("Points Count:") + QString::number(points_inline_curr) + "\n"
					+ tr("Pre-Process(load data):") + QString::number((float)e1_time_curr / 1000, 'f', 2) + "ms\n"
					+ tr("All-Cal(Interp/Search/ICGN/Copy):") + QString::number((float)e2_time_curr / 1000, 'f', 2) + "ms\n"
					+ tr(":INCLUDING-ICGN:") + QString::number(icgn_time_curr) + "ms\n"
					+ tr("Save:") + QString::number((float)e3_time_curr / 1000, 'f', 2) + "ms");
				emit send_current_result_3d(cur_index, *result_ref_3d, Cal_for_line_all, last_image[0]);
				emit send_current_points_result_3d(Cal_for_point, Cal_for_line, last_image);
				
				for (int cs = 0; cs < Cal_for_point.size(); cs++)
				{
					Cal_for_point[cs].clear();
				}
				for (int cs = 0; cs < Cal_for_line.size(); cs++)
				{
					Cal_for_line[cs].clear();
				}
				for (int cs = 0; cs < Cal_for_line_all.size(); cs++)
				{
					Cal_for_line_all[cs].clear();
				}
			}
			e3_time_curr_all += e3_time_curr;
			cal_number++;
			revi_thread->advance_all_once();
			cur_index++;
		}
		long long time_all_now = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
		QString time_label;
		time_all_now_bf = time_all_now;
		long long diff = time_all_now - time_all_begin; // 时间差（毫秒）
		long long seconds = diff / 1000000; // 转换为秒

		long long hours = seconds / 3600;
		long long minutes = (seconds % 3600) / 60;
		long long secs = seconds % 60;

		if (hours > 0) {
			time_label = QString("%1h:%2m:%3s").arg(hours).arg(minutes, 2, 10, QChar('0')).arg(secs, 2, 10, QChar('0'));
		}
		else if (minutes > 0) {
			time_label = QString("%1m:%2s").arg(minutes).arg(secs, 2, 10, QChar('0'));
		}
		else {
			time_label = QString("%1s").arg(secs);
		}
		speed_curr = (points_inline_curr_all) / (((float)(e1_time_curr_all + e2_time_curr_all + e3_time_curr_all)) / 1000.0 / 1000.0) / 1000.0;
		if (speed_curr > 1)
		{
			emit send_speed(QString::number(speed_curr, 'f', 1) + "Kpoi/second");
		}
		else
		{
			emit send_speed(QString::number(speed_curr * 1000, 'f', 1) + "poi/second");
		}
		emit send_using_time(time_label);
		points_inline_curr_all = (float)points_inline_curr_all / (float)cal_number;
		emit send_speed_inf(tr("Points Count:") + QString::number(points_inline_curr) + "\n"
			+ tr("Pre-Process(load data):") + QString::number((float)e1_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms\n"
			+ tr("All-Cal(Interp/Search/ICGN/Copy):") + QString::number((float)e2_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms\n"
			+ tr(":INCLUDING-ICGN:") + QString::number((float)icgn_time_curr_all / (float)cal_number, 'f', 1) + "ms\n"
			+ tr("Save:") + QString::number((float)e3_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms");
		emit send_current_points_result_3d(Cal_for_point, Cal_for_line, last_image);
		
		emit send_current_result_3d(cur_index - 1, *result_ref_3d, Cal_for_line_all, last_image[0]);
		for (int cs = 0; cs < Cal_for_point.size(); cs++)
		{
			Cal_for_point[cs].clear();
		}
		for (int cs = 0; cs < Cal_for_line.size(); cs++)
		{
			Cal_for_line[cs].clear();
		}
		for (int cs = 0; cs < Cal_for_line_all.size(); cs++)
		{
			Cal_for_line_all[cs].clear();
		}
		saver->need_stop = true;
		while (saver->isRunning())
		{
			msleep(1);
		}
		delete saver;
	}
	break;
	case 3:
	{

		std::vector<DIC_Result_3D_struct_point> point_result;
		point_result.resize(sind_points_for_Cal.size());
		for (int cs = 0; cs < point_result.size(); cs++)
		{
			if (result_ref_3d->at_result_valid(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y)
				&& result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).valid)
			{
				point_result[cs].View[0].Index_pixel.x = sind_points_for_Cal[cs].pos.x;
				point_result[cs].View[0].Index_pixel.y = sind_points_for_Cal[cs].pos.y;
				for (int cc = 1; cc < View_number; cc++)
				{
					point_result[cs].View[cc].Cur_pixel = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].Cur_pixel;
					point_result[cs].View[cc].Displace_pixel = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].Displace_pixel;
					point_result[cs].View[cc].dudp1 = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].dudp1;
					point_result[cs].View[cc].dudp2 = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].dudp2;
					point_result[cs].View[cc].dudp3 = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].dudp3;
					point_result[cs].View[cc].dudp4 = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].dudp4;
					point_result[cs].View[cc].dudp5 = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].dudp5;
					point_result[cs].View[cc].dvdp1 = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].dvdp1;
					point_result[cs].View[cc].dvdp2 = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].dvdp2;
					point_result[cs].View[cc].dvdp3 = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].dvdp3;
					point_result[cs].View[cc].dvdp4 = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].dvdp4;
					point_result[cs].View[cc].dvdp5 = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].dvdp5;
					point_result[cs].View[cc].valid = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].valid;
				}
			}
			else
			{
				point_result[cs].valid = false;
			}
		}
		auto time_all_begin = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
		long long time_all_now_bf = time_all_begin;

		float e1_time_curr = 0;
		float e2_time_curr = 0;
		float e3_time_curr = 0;
		float icgn_time_curr = 0;
		int points_inline_curr = 0;

		float e1_time_curr_all = 0;
		float e2_time_curr_all = 0;
		float e3_time_curr_all = 0;
		float icgn_time_curr_all = 0;
		int points_inline_curr_all = 0;
		float speed_curr = 0;
		int cal_number = 0;
		ImageLoaderThread_multiview* loader = new ImageLoaderThread_multiview(Image_file_serial, View_number, data_read_mode, Image_file_serial_point, Image_file_serial_struct);
		loader->start();
		std::vector<DIC::Image2D*> cur_I_se(View_number);
		for (int cur_index = 0; cur_index < Image_file_serial[0].size(); cur_index++)
		{
			if (need_stop)
			{
				loader->stop();
				break;
			}
			if (has_used_s1)
			{
				s1 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
				has_used_s1 = false;
			}
			auto imgData = loader->getCurrentImage();
			if (imgData.size() == 0)
			{
				cur_index--;
				continue;
			}
			bool read_all = true;
			for (int ii = 0; ii < View_number; ii++)
			{
				cur_I_se[ii] = &(imgData[ii]->image);
				if (!cur_I_se[ii]->load_valid_image)
				{
					read_all = false;
					break;
				}
				cur_I_se[ii]->copy_fftwplan(Ref_image);
			}
			if (!read_all)
			{
				continue;
			}
			if (cur_index == 0)
			{
				time_zero = imgData[0]->image.imag_info.camera_time;
			}
			float time_de = cur_index + 1;
			if (time_zero != -1 && imgData[0]->image.imag_info.real_time)
			{
				time_de = (float)(imgData[0]->image.imag_info.camera_time - time_zero) / 100000000.0;
			}
			has_used_s1 = true;
			long long time_echo = 0;
			long long time_cos = 0;
			auto e1 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s1;
			auto s2 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
			DIC::DIC_algorithm::calculation_3D_global_point(Ref_image,
				cur_I_se,
				Calibration_params_vec,
				View_number,
				sind_points_for_Cal,
				&point_result,
				Parm_for_Cal,
				false,
				&time_echo,
				&time_cos);
			for (int dicn = 0; dicn < View_number; dicn++)
			{
				last_image[dicn] = cur_I_se[dicn]->cv_mat;
			}
			long long time_all_now = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
			auto e2 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s2;
			auto s3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();

			int vliad_ns = 0;

			for (int cs = 0; cs < point_cal.size(); cs++)
			{
				if (!exist_result[cs] && point_result[point_index[cs]].valid)
				{
					ref_result[cs] = point_result[point_index[cs]].Cur_xyz;
					exist_result[cs] = true;
				}
				if (point_result[point_index[cs]].valid)
				{
					auto P_TEMP = Point_3D_struct_d(
						point_result[point_index[cs]].Cur_xyz.x
						, point_result[point_index[cs]].Cur_xyz.y
						, point_result[point_index[cs]].Cur_xyz.z
						, point_result[point_index[cs]].Cur_xyz.x - ref_result[cs].x
						, point_result[point_index[cs]].Cur_xyz.y - ref_result[cs].y
						, point_result[point_index[cs]].Cur_xyz.z - ref_result[cs].z
						, sqrt((point_result[point_index[cs]].Cur_xyz.x - ref_result[cs].x) * (point_result[point_index[cs]].Cur_xyz.x - ref_result[cs].x)
							+ (point_result[point_index[cs]].Cur_xyz.y - ref_result[cs].y) * (point_result[point_index[cs]].Cur_xyz.y - ref_result[cs].y)
							+ (point_result[point_index[cs]].Cur_xyz.z - ref_result[cs].z) * (point_result[point_index[cs]].Cur_xyz.z - ref_result[cs].z))
						, -time_de);

					for (int dicn = 0; dicn < MAX_DIC_VIEW; dicn++)
					{
						P_TEMP.x_view[dicn] = point_result[point_index[cs]].View[dicn].Cur_pixel.x;
						P_TEMP.y_view[dicn] = point_result[point_index[cs]].View[dicn].Cur_pixel.y;
					}
					Cal_for_point[cs].push_back(P_TEMP);
					vliad_ns++;
				}
				else
				{
					Cal_for_point[cs].push_back(Point_3D_struct_d());
				}

			}
			for (int cs = 0; cs < line_cal.size(); cs++)
			{
				if (!exist_result_line[cs]
					&& point_result[linet_index[cs][0]].valid
					&& point_result[linet_index[cs][1]].valid)
				{

					double dx = point_result[linet_index[cs][0]].Cur_xyz.x - point_result[linet_index[cs][0]].Cur_xyz.x;
					double dy = point_result[linet_index[cs][0]].Cur_xyz.y - point_result[linet_index[cs][0]].Cur_xyz.y;
					double dz = point_result[linet_index[cs][0]].Cur_xyz.z - point_result[linet_index[cs][0]].Cur_xyz.z;

					double thetax = -atan2(dx, dy) * 180.0 / M_PI;
					double thetay = -atan2(dy, dz) * 180.0 / M_PI;
					double thetaz = -atan2(dx, dz) * 180.0 / M_PI;

					double length = sqrt(dx * dx + dy * dy + dz * dz);

					ref_result_line[cs].l = length;
					ref_result_line[cs].thetax = thetax;
					ref_result_line[cs].thetay = thetay;
					ref_result_line[cs].thetaz = thetaz;

					exist_result_line[cs] = true;
					ref_result_line_thetax[cs] = thetax;
					ref_result_line_theta_dx[cs] = 0;
					ref_result_line_thetax[cs] = thetay;
					ref_result_line_theta_dy[cs] = 0;
					ref_result_line_thetax[cs] = thetaz;
					ref_result_line_theta_dz[cs] = 0;
				}

				std::vector<float> index_x_for_re_vec[MAX_DIC_VIEW];
				std::vector<float> index_y_for_re_vec[MAX_DIC_VIEW];
				float l_for_re_vec;
				float dl_for_re_vec;
				float thetax_for_re_vec;
				float dthetax_for_re_vec;
				float thetay_for_re_vec;
				float dthetay_for_re_vec;
				float thetaz_for_re_vec;
				float dthetaz_for_re_vec;

				for (int ps = 0; ps < 2; ps++)
				{
					if (point_result[linet_index[cs][ps]].valid)
					{
						for (int dicn = 0; dicn < MAX_DIC_VIEW; dicn++)
						{
							index_x_for_re_vec[dicn].push_back(point_result[linet_index[cs][ps]].View[dicn].Cur_pixel.x);
							index_y_for_re_vec[dicn].push_back(point_result[linet_index[cs][ps]].View[dicn].Cur_pixel.y);
						}
					}
					else
					{
						for (int dicn = 0; dicn < MAX_DIC_VIEW; dicn++)
						{
							index_x_for_re_vec[dicn].push_back(NAN);
							index_y_for_re_vec[dicn].push_back(NAN);
						}
					}
				}
				if (point_result[linet_index[cs][0]].valid
					&& point_result[linet_index[cs][1]].valid)
				{
					double dx = point_result[linet_index[cs][1]].Cur_xyz.x - point_result[linet_index[cs][0]].Cur_xyz.x;
					double dy = point_result[linet_index[cs][1]].Cur_xyz.y - point_result[linet_index[cs][0]].Cur_xyz.y;
					double dz = point_result[linet_index[cs][1]].Cur_xyz.z - point_result[linet_index[cs][0]].Cur_xyz.z;

					double cur_thetax = -atan2(dx, dy) * 180.0 / M_PI;
					double cur_thetay = -atan2(dy, dz) * 180.0 / M_PI;
					double cur_thetaz = -atan2(dx, dz) * 180.0 / M_PI;
					double l_npw = sqrt(dx * dx + dy * dy + dz * dz);
					double dthetax = cur_thetax - ref_result_line_thetax[cs];
					double dthetay = cur_thetay - ref_result_line_thetay[cs];
					double dthetaz = cur_thetaz - ref_result_line_thetaz[cs];
					while (dthetax > 180) dthetax -= 360;
					while (dthetax < -180) dthetax += 360;
					dthetax += ref_result_line_theta_dx[cs];

					while (dthetay > 180) dthetay -= 360;
					while (dthetay < -180) dthetay += 360;
					dthetay += ref_result_line_theta_dy[cs];

					while (dthetaz > 180) dthetaz -= 360;
					while (dthetaz < -180) dthetaz += 360;
					dthetaz += ref_result_line_theta_dz[cs];
					l_for_re_vec = l_npw;
					dl_for_re_vec = (l_npw - ref_result_line[cs].l) / ref_result_line[cs].l;
					thetax_for_re_vec = ref_result_line[cs].thetax + dthetax;
					thetay_for_re_vec = ref_result_line[cs].thetay + dthetay;
					thetaz_for_re_vec = ref_result_line[cs].thetaz + dthetaz;
					dthetax_for_re_vec = dthetax;
					dthetay_for_re_vec = dthetay;
					dthetaz_for_re_vec = dthetaz;
				}
				else
				{
					l_for_re_vec = NAN;
					dl_for_re_vec = NAN;
					thetax_for_re_vec = NAN;
					thetay_for_re_vec = NAN;
					thetaz_for_re_vec = NAN;
					dthetax_for_re_vec = NAN;
					dthetay_for_re_vec = NAN;
					dthetaz_for_re_vec = NAN;
				}

				auto PL_TEMP = Point_3D_struct_line(l_for_re_vec, thetax_for_re_vec, thetay_for_re_vec, thetaz_for_re_vec
					, dl_for_re_vec, dthetax_for_re_vec, dthetay_for_re_vec, dthetaz_for_re_vec, -time_de);

				for (int ps = 0; ps < 2; ps++)
				{
					for (int dicn = 0; dicn < MAX_DIC_VIEW; dicn++)
					{
						PL_TEMP.index_x[ps][dicn] = index_x_for_re_vec[dicn][ps];
						PL_TEMP.index_y[ps][dicn] = index_y_for_re_vec[dicn][ps];
					}
				}
				Cal_for_line[cs].push_back(PL_TEMP);
			}

			auto e3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s3;
			speed_curr = ((float)(vliad_ns)) / (((float)(e1 + e2 + e3)) / 1000.0 / 1000.0) / 1000.0;
			e1_time_curr = e1;
			e2_time_curr = e2;
			e3_time_curr = e3;
			e1_time_curr_all += e1_time_curr;
			e2_time_curr_all += e2_time_curr;
			points_inline_curr = (vliad_ns);
			points_inline_curr_all += points_inline_curr;
			icgn_time_curr = time_cos;
			icgn_time_curr_all += icgn_time_curr;
			if ((time_all_now - time_all_now_bf) > 200 * 1000)
			{
				QString time_label;
				time_all_now_bf = time_all_now;
				long long diff = time_all_now - time_all_begin; // 时间差（毫秒）
				long long seconds = diff / 1000000; // 转换为秒

				long long hours = seconds / 3600;
				long long minutes = (seconds % 3600) / 60;
				long long secs = seconds % 60;

				if (hours > 0) {
					time_label = QString("%1h:%2m:%3s").arg(hours).arg(minutes, 2, 10, QChar('0')).arg(secs, 2, 10, QChar('0'));
				}
				else if (minutes > 0) {
					time_label = QString("%1m:%2s").arg(minutes).arg(secs, 2, 10, QChar('0'));
				}
				else {
					time_label = QString("%1s").arg(secs);
				}
				emit send_using_time(time_label);
				if (speed_curr > 1)
				{
					emit send_speed(QString::number(speed_curr, 'f', 1) + "Kpoi/second");
				}
				else
				{
					emit send_speed(QString::number(speed_curr * 1000, 'f', 1) + "poi/second");
				}
				e3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s3;
				e3_time_curr = e3;
				emit send_speed_inf(tr("Points Count:") + QString::number(points_inline_curr) + "\n"
					+ tr("Pre-Process(load data):") + QString::number((float)e1_time_curr / 1000, 'f', 2) + "ms\n"
					+ tr("All-Cal(Interp/Search/ICGN/Copy):") + QString::number((float)e2_time_curr / 1000, 'f', 2) + "ms\n"
					+ tr(":INCLUDING-ICGN:") + QString::number(icgn_time_curr) + "ms\n"
					+ tr("Save:") + QString::number((float)e3_time_curr / 1000, 'f', 2) + "ms");
				emit send_current_points_result_3d(Cal_for_point, Cal_for_line, last_image);
				
				for (int cs = 0; cs < Cal_for_point.size(); cs++)
				{
					Cal_for_point[cs].clear();
				}
				for (int cs = 0; cs < Cal_for_line.size(); cs++)
				{
					Cal_for_line[cs].clear();
				}
			}
			e3_time_curr_all += e3_time_curr;
			cal_number++;
			loader->advance();
		}
		long long time_all_now = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
		QString time_label;
		time_all_now_bf = time_all_now;
		long long diff = time_all_now - time_all_begin; // 时间差（毫秒）
		long long seconds = diff / 1000000; // 转换为秒

		long long hours = seconds / 3600;
		long long minutes = (seconds % 3600) / 60;
		long long secs = seconds % 60;

		if (hours > 0) {
			time_label = QString("%1h:%2m:%3s").arg(hours).arg(minutes, 2, 10, QChar('0')).arg(secs, 2, 10, QChar('0'));
		}
		else if (minutes > 0) {
			time_label = QString("%1m:%2s").arg(minutes).arg(secs, 2, 10, QChar('0'));
		}
		else {
			time_label = QString("%1s").arg(secs);
		}
		speed_curr = (points_inline_curr_all) / (((float)(e1_time_curr_all + e2_time_curr_all + e3_time_curr_all)) / 1000.0 / 1000.0) / 1000.0;
		if (speed_curr > 1)
		{
			emit send_speed(QString::number(speed_curr, 'f', 1) + "Kpoi/second");
		}
		else
		{
			emit send_speed(QString::number(speed_curr * 1000, 'f', 1) + "poi/second");
		}
		emit send_using_time(time_label);
		points_inline_curr_all = (float)points_inline_curr_all / (float)cal_number;
		emit send_speed_inf(tr("Points Count:") + QString::number(points_inline_curr) + "\n"
			+ tr("Pre-Process(load data):") + QString::number((float)e1_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms\n"
			+ tr("All-Cal(Interp/Search/ICGN/Copy):") + QString::number((float)e2_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms\n"
			+ tr(":INCLUDING-ICGN:") + QString::number((float)icgn_time_curr_all / (float)cal_number, 'f', 1) + "ms\n"
			+ tr("Save:") + QString::number((float)e3_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms");
		emit send_current_points_result_3d(Cal_for_point, Cal_for_line, last_image);
		
		for (int cs = 0; cs < Cal_for_point.size(); cs++)
		{
			Cal_for_point[cs].clear();
		}
		for (int cs = 0; cs < Cal_for_line.size(); cs++)
		{
			Cal_for_line[cs].clear();
		}
		loader->stop();
		while (loader->isRunning())
		{
			msleep(2);
		}
		delete loader;
	}
	break;
	case 4:
	{

		std::vector<DIC_Result_3D_struct_point> point_result;
		point_result.resize(sind_points_for_Cal.size());
		for (int cs = 0; cs < point_result.size(); cs++)
		{
			if (result_ref_3d->at_result_valid(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y)
				&& result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).valid)
			{
				point_result[cs].View[0].Index_pixel.x = sind_points_for_Cal[cs].pos.x;
				point_result[cs].View[0].Index_pixel.y = sind_points_for_Cal[cs].pos.y;
				for (int cc = 1; cc < View_number; cc++)
				{
					point_result[cs].View[cc].Cur_pixel = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].Cur_pixel;
					point_result[cs].View[cc].Displace_pixel = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].Displace_pixel;
					point_result[cs].View[cc].dudp1 = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].dudp1;
					point_result[cs].View[cc].dudp2 = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].dudp2;
					point_result[cs].View[cc].dudp3 = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].dudp3;
					point_result[cs].View[cc].dudp4 = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].dudp4;
					point_result[cs].View[cc].dudp5 = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].dudp5;
					point_result[cs].View[cc].dvdp1 = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].dvdp1;
					point_result[cs].View[cc].dvdp2 = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].dvdp2;
					point_result[cs].View[cc].dvdp3 = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].dvdp3;
					point_result[cs].View[cc].dvdp4 = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].dvdp4;
					point_result[cs].View[cc].dvdp5 = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].dvdp5;
					point_result[cs].View[cc].valid = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].valid;
				}
			}
			else
			{
				point_result[cs].valid = false;
			}
		}
		auto time_all_begin = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
		long long time_all_now_bf = time_all_begin;

		float e1_time_curr = 0;
		float e2_time_curr = 0;
		float e3_time_curr = 0;
		float icgn_time_curr = 0;
		int points_inline_curr = 0;

		float e1_time_curr_all = 0;
		float e2_time_curr_all = 0;
		float e3_time_curr_all = 0;
		float icgn_time_curr_all = 0;
		int points_inline_curr_all = 0;
		float speed_curr = 0;
		int cur_index = 1;
		int cal_number = 0;
		ImageLoaderThread_update_multiview* loader = new ImageLoaderThread_update_multiview(Image_file, data_read_mode, filters, Image_file_last, View_number);
		loader->start();
		std::vector<DIC::Image2D*> cur_I_se(View_number);

		while (1)
		{
			if (need_stop)
			{
				loader->stop();
				break;
			}
			if (has_used_s1)
			{
				s1 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
				has_used_s1 = false;
			}
			auto imgData = loader->getCurrentImage();
			if (imgData.size() == 0)
			{
				continue;
			}
			bool read_all = true;
			for (int ii = 0; ii < View_number; ii++)
			{
				cur_I_se[ii] = &(imgData[ii]->image);
				if (!cur_I_se[ii]->load_valid_image)
				{
					read_all = false;
					break;
				}
				cur_I_se[ii]->copy_fftwplan(Ref_image);
			}
			if (!read_all)
			{
				continue;;
			}
			if (cur_index == 1)
			{
				time_zero = imgData[0]->image.imag_info.camera_time;
			}
			float time_de = cur_index;
			if (time_zero != -1 && imgData[0]->image.imag_info.real_time)
			{
				time_de = (float)(imgData[0]->image.imag_info.camera_time - time_zero) / 100000000.0;
			}
			has_used_s1 = true;
			long long time_echo = 0;
			long long time_cos = 0;
			auto e1 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s1;
			auto s2 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
			DIC::DIC_algorithm::calculation_3D_global_point(Ref_image,
				cur_I_se,
				Calibration_params_vec,
				View_number,
				sind_points_for_Cal,
				&point_result,
				Parm_for_Cal,
				false,
				&time_echo,
				&time_cos);
			for (int dicn = 0; dicn < View_number; dicn++)
			{
				last_image[dicn] = cur_I_se[dicn]->cv_mat;
			}

			long long time_all_now = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
			auto e2 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s2;
			auto s3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();

			int vliad_ns = 0;

			for (int cs = 0; cs < point_cal.size(); cs++)
			{
				if (!exist_result[cs] && point_result[point_index[cs]].valid)
				{
					ref_result[cs] = point_result[point_index[cs]].Cur_xyz;
					exist_result[cs] = true;
				}
				if (point_result[point_index[cs]].valid)
				{
					auto P_TEMP = Point_3D_struct_d(
						point_result[point_index[cs]].Cur_xyz.x
						, point_result[point_index[cs]].Cur_xyz.y
						, point_result[point_index[cs]].Cur_xyz.z
						, point_result[point_index[cs]].Cur_xyz.x - ref_result[cs].x
						, point_result[point_index[cs]].Cur_xyz.y - ref_result[cs].y
						, point_result[point_index[cs]].Cur_xyz.z - ref_result[cs].z
						, sqrt((point_result[point_index[cs]].Cur_xyz.x - ref_result[cs].x) * (point_result[point_index[cs]].Cur_xyz.x - ref_result[cs].x)
							+ (point_result[point_index[cs]].Cur_xyz.y - ref_result[cs].y) * (point_result[point_index[cs]].Cur_xyz.y - ref_result[cs].y)
							+ (point_result[point_index[cs]].Cur_xyz.z - ref_result[cs].z) * (point_result[point_index[cs]].Cur_xyz.z - ref_result[cs].z))
						, -time_de);

					for (int dicn = 0; dicn < MAX_DIC_VIEW; dicn++)
					{
						P_TEMP.x_view[dicn] = point_result[point_index[cs]].View[dicn].Cur_pixel.x;
						P_TEMP.y_view[dicn] = point_result[point_index[cs]].View[dicn].Cur_pixel.y;
					}
					Cal_for_point[cs].push_back(P_TEMP);
					vliad_ns++;
				}
				else
				{
					Cal_for_point[cs].push_back(Point_3D_struct_d());
				}

			}
			for (int cs = 0; cs < line_cal.size(); cs++)
			{
				if (!exist_result_line[cs]
					&& point_result[linet_index[cs][0]].valid
					&& point_result[linet_index[cs][1]].valid)
				{

					double dx = point_result[linet_index[cs][0]].Cur_xyz.x - point_result[linet_index[cs][0]].Cur_xyz.x;
					double dy = point_result[linet_index[cs][0]].Cur_xyz.y - point_result[linet_index[cs][0]].Cur_xyz.y;
					double dz = point_result[linet_index[cs][0]].Cur_xyz.z - point_result[linet_index[cs][0]].Cur_xyz.z;

					double thetax = -atan2(dx, dy) * 180.0 / M_PI;
					double thetay = -atan2(dy, dz) * 180.0 / M_PI;
					double thetaz = -atan2(dx, dz) * 180.0 / M_PI;

					double length = sqrt(dx * dx + dy * dy + dz * dz);

					ref_result_line[cs].l = length;
					ref_result_line[cs].thetax = thetax;
					ref_result_line[cs].thetay = thetay;
					ref_result_line[cs].thetaz = thetaz;

					exist_result_line[cs] = true;
					ref_result_line_thetax[cs] = thetax;
					ref_result_line_theta_dx[cs] = 0;
					ref_result_line_thetax[cs] = thetay;
					ref_result_line_theta_dy[cs] = 0;
					ref_result_line_thetax[cs] = thetaz;
					ref_result_line_theta_dz[cs] = 0;
				}

				std::vector<float> index_x_for_re_vec[MAX_DIC_VIEW];
				std::vector<float> index_y_for_re_vec[MAX_DIC_VIEW];

				float l_for_re_vec;
				float dl_for_re_vec;
				float thetax_for_re_vec;
				float dthetax_for_re_vec;
				float thetay_for_re_vec;
				float dthetay_for_re_vec;
				float thetaz_for_re_vec;
				float dthetaz_for_re_vec;

				for (int ps = 0; ps < 2; ps++)
				{
					if (point_result[linet_index[cs][ps]].valid)
					{
						for (int dicn = 0; dicn < MAX_DIC_VIEW; dicn++)
						{
							index_x_for_re_vec[dicn].push_back(point_result[linet_index[cs][ps]].View[dicn].Cur_pixel.x);
							index_y_for_re_vec[dicn].push_back(point_result[linet_index[cs][ps]].View[dicn].Cur_pixel.y);
						}
					}
					else
					{
						for (int dicn = 0; dicn < MAX_DIC_VIEW; dicn++)
						{
							index_x_for_re_vec[dicn].push_back(NAN);
							index_y_for_re_vec[dicn].push_back(NAN);
						}
					}
				}
				if (point_result[linet_index[cs][0]].valid
					&& point_result[linet_index[cs][1]].valid)
				{
					double dx = point_result[linet_index[cs][1]].Cur_xyz.x - point_result[linet_index[cs][0]].Cur_xyz.x;
					double dy = point_result[linet_index[cs][1]].Cur_xyz.y - point_result[linet_index[cs][0]].Cur_xyz.y;
					double dz = point_result[linet_index[cs][1]].Cur_xyz.z - point_result[linet_index[cs][0]].Cur_xyz.z;

					double cur_thetax = -atan2(dx, dy) * 180.0 / M_PI;
					double cur_thetay = -atan2(dy, dz) * 180.0 / M_PI;
					double cur_thetaz = -atan2(dx, dz) * 180.0 / M_PI;
					double l_npw = sqrt(dx * dx + dy * dy + dz * dz);
					double dthetax = cur_thetax - ref_result_line_thetax[cs];
					double dthetay = cur_thetay - ref_result_line_thetay[cs];
					double dthetaz = cur_thetaz - ref_result_line_thetaz[cs];
					while (dthetax > 180) dthetax -= 360;
					while (dthetax < -180) dthetax += 360;
					dthetax += ref_result_line_theta_dx[cs];

					while (dthetay > 180) dthetay -= 360;
					while (dthetay < -180) dthetay += 360;
					dthetay += ref_result_line_theta_dy[cs];

					while (dthetaz > 180) dthetaz -= 360;
					while (dthetaz < -180) dthetaz += 360;
					dthetaz += ref_result_line_theta_dz[cs];
					l_for_re_vec = l_npw;
					dl_for_re_vec = (l_npw - ref_result_line[cs].l) / ref_result_line[cs].l;
					thetax_for_re_vec = ref_result_line[cs].thetax + dthetax;
					thetay_for_re_vec = ref_result_line[cs].thetay + dthetay;
					thetaz_for_re_vec = ref_result_line[cs].thetaz + dthetaz;
					dthetax_for_re_vec = dthetax;
					dthetay_for_re_vec = dthetay;
					dthetaz_for_re_vec = dthetaz;
				}
				else
				{
					l_for_re_vec = NAN;
					dl_for_re_vec = NAN;
					thetax_for_re_vec = NAN;
					thetay_for_re_vec = NAN;
					thetaz_for_re_vec = NAN;
					dthetax_for_re_vec = NAN;
					dthetay_for_re_vec = NAN;
					dthetaz_for_re_vec = NAN;
				}

				auto PL_TEMP = Point_3D_struct_line(l_for_re_vec, thetax_for_re_vec, thetay_for_re_vec, thetaz_for_re_vec
					, dl_for_re_vec, dthetax_for_re_vec, dthetay_for_re_vec, dthetaz_for_re_vec, -time_de);

				for (int ps = 0; ps < 2; ps++)
				{
					for (int dicn = 0; dicn < MAX_DIC_VIEW; dicn++)
					{
						PL_TEMP.index_x[ps][dicn] = index_x_for_re_vec[dicn][ps];
						PL_TEMP.index_y[ps][dicn] = index_y_for_re_vec[dicn][ps];
					}
				}
				Cal_for_line[cs].push_back(PL_TEMP);
			}
			auto e3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s3;
			speed_curr = ((float)(vliad_ns)) / (((float)(e1 + e2 + e3)) / 1000.0 / 1000.0) / 1000.0;
			e1_time_curr = e1;
			e2_time_curr = e2;
			e3_time_curr = e3;
			e1_time_curr_all += e1_time_curr;
			e2_time_curr_all += e2_time_curr;
			points_inline_curr = (vliad_ns);
			points_inline_curr_all += points_inline_curr;
			icgn_time_curr = time_cos;
			icgn_time_curr_all += icgn_time_curr;
			if ((time_all_now - time_all_now_bf) > 200 * 1000)
			{
				QString time_label;
				time_all_now_bf = time_all_now;
				long long diff = time_all_now - time_all_begin; // 时间差（毫秒）
				long long seconds = diff / 1000000; // 转换为秒

				long long hours = seconds / 3600;
				long long minutes = (seconds % 3600) / 60;
				long long secs = seconds % 60;

				if (hours > 0) {
					time_label = QString("%1h:%2m:%3s").arg(hours).arg(minutes, 2, 10, QChar('0')).arg(secs, 2, 10, QChar('0'));
				}
				else if (minutes > 0) {
					time_label = QString("%1m:%2s").arg(minutes).arg(secs, 2, 10, QChar('0'));
				}
				else {
					time_label = QString("%1s").arg(secs);
				}
				emit send_using_time(time_label);
				if (speed_curr > 1)
				{
					emit send_speed(QString::number(speed_curr, 'f', 1) + "Kpoi/second");
				}
				else
				{
					emit send_speed(QString::number(speed_curr * 1000, 'f', 1) + "poi/second");
				}
				e3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s3;
				e3_time_curr = e3;
				emit send_speed_inf(tr("Points Count:") + QString::number(points_inline_curr) + "\n"
					+ tr("Pre-Process(load data):") + QString::number((float)e1_time_curr / 1000, 'f', 2) + "ms\n"
					+ tr("All-Cal(Interp/Search/ICGN/Copy):") + QString::number((float)e2_time_curr / 1000, 'f', 2) + "ms\n"
					+ tr(":INCLUDING-ICGN:") + QString::number(icgn_time_curr) + "ms\n"
					+ tr("Save:") + QString::number((float)e3_time_curr / 1000, 'f', 2) + "ms");
				emit send_current_points_result_3d(Cal_for_point, Cal_for_line, last_image);
				
				for (int cs = 0; cs < Cal_for_point.size(); cs++)
				{
					Cal_for_point[cs].clear();
				}
				for (int cs = 0; cs < Cal_for_line.size(); cs++)
				{
					Cal_for_line[cs].clear();
				}
			}
			e3_time_curr_all += e3_time_curr;
			cal_number++;
			loader->advance();
			cur_index ++ ;
		}
		long long time_all_now = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
		QString time_label;
		time_all_now_bf = time_all_now;
		long long diff = time_all_now - time_all_begin; // 时间差（毫秒）
		long long seconds = diff / 1000000; // 转换为秒

		long long hours = seconds / 3600;
		long long minutes = (seconds % 3600) / 60;
		long long secs = seconds % 60;

		if (hours > 0) {
			time_label = QString("%1h:%2m:%3s").arg(hours).arg(minutes, 2, 10, QChar('0')).arg(secs, 2, 10, QChar('0'));
		}
		else if (minutes > 0) {
			time_label = QString("%1m:%2s").arg(minutes).arg(secs, 2, 10, QChar('0'));
		}
		else {
			time_label = QString("%1s").arg(secs);
		}
		speed_curr = (points_inline_curr_all) / (((float)(e1_time_curr_all + e2_time_curr_all + e3_time_curr_all)) / 1000.0 / 1000.0) / 1000.0;
		if (speed_curr > 1)
		{
			emit send_speed(QString::number(speed_curr, 'f', 1) + "Kpoi/second");
		}
		else
		{
			emit send_speed(QString::number(speed_curr * 1000, 'f', 1) + "poi/second");
		}
		emit send_using_time(time_label);
		points_inline_curr_all = (float)points_inline_curr_all / (float)cal_number;
		emit send_speed_inf(tr("Points Count:") + QString::number(points_inline_curr) + "\n"
			+ tr("Pre-Process(load data):") + QString::number((float)e1_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms\n"
			+ tr("All-Cal(Interp/Search/ICGN/Copy):") + QString::number((float)e2_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms\n"
			+ tr(":INCLUDING-ICGN:") + QString::number((float)icgn_time_curr_all / (float)cal_number, 'f', 1) + "ms\n"
			+ tr("Save:") + QString::number((float)e3_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms");
		emit send_current_points_result_3d(Cal_for_point, Cal_for_line, last_image);
		
		for (int cs = 0; cs < Cal_for_point.size(); cs++)
		{
			Cal_for_point[cs].clear();
		}
		for (int cs = 0; cs < Cal_for_line.size(); cs++)
		{
			Cal_for_line[cs].clear();
		}
		loader->stop();
		while (loader->isRunning())
		{
			msleep(2);
		}
		delete loader;
	}
	break;
	case 5:
	{

		if (revi_thread == nullptr)
		{
			break;
		}
		std::vector<DIC_Result_3D_struct_point> point_result;
		point_result.resize(sind_points_for_Cal.size());
		for (int cs = 0; cs < point_result.size(); cs++)
		{
			if (result_ref_3d->at_result_valid(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y)
				&& result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).valid)
			{
				point_result[cs].View[0].Index_pixel.x = sind_points_for_Cal[cs].pos.x;
				point_result[cs].View[0].Index_pixel.y = sind_points_for_Cal[cs].pos.y;
				for (int cc = 1; cc < View_number; cc++)
				{
					point_result[cs].View[cc].Cur_pixel = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].Cur_pixel;
					point_result[cs].View[cc].Displace_pixel = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].Displace_pixel;
					point_result[cs].View[cc].dudp1 = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].dudp1;
					point_result[cs].View[cc].dudp2 = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].dudp2;
					point_result[cs].View[cc].dudp3 = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].dudp3;
					point_result[cs].View[cc].dudp4 = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].dudp4;
					point_result[cs].View[cc].dudp5 = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].dudp5;
					point_result[cs].View[cc].dvdp1 = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].dvdp1;
					point_result[cs].View[cc].dvdp2 = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].dvdp2;
					point_result[cs].View[cc].dvdp3 = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].dvdp3;
					point_result[cs].View[cc].dvdp4 = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].dvdp4;
					point_result[cs].View[cc].dvdp5 = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].dvdp5;
					point_result[cs].View[cc].valid = result_ref_3d->at_result(sind_points_for_Cal[cs].pos.x, sind_points_for_Cal[cs].pos.y).View[cc].valid;
				}
			}
			else
			{
				point_result[cs].valid = false;
			}
		}
		auto time_all_begin = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
		long long time_all_now_bf = time_all_begin;

		float e1_time_curr = 0;
		float e2_time_curr = 0;
		float e3_time_curr = 0;
		float icgn_time_curr = 0;
		int points_inline_curr = 0;

		float e1_time_curr_all = 0;
		float e2_time_curr_all = 0;
		float e3_time_curr_all = 0;
		float icgn_time_curr_all = 0;
		int points_inline_curr_all = 0;
		float speed_curr = 0;
		int cur_index = 1;
		int cal_number = 0;
		std::vector<std::vector<DIC::Image2D*>> cur_I_se(View_number);

		while (1)
		{
			if (need_stop)
			{
				revi_thread->stop();
				break;
			}
			if (has_used_s1)
			{
				s1 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
				has_used_s1 = false;
			}
			auto imgData = revi_thread->getCurrentImages_all(cocurrent_number);
			if (imgData.size() == 0 || imgData[0].size() == 0)
			{
				continue;
			}
			if (cal_number == 0)
			{
				revi_thread->re_set_rate();
				time_zero = imgData[0][0]->time;
			}
			bool read_all = true;
			cur_I_se.clear();
			cur_I_se.resize(View_number);
			for (int ii = 0; ii < View_number; ii++)
			{
				cur_I_se[ii].resize(imgData[ii].size());
				for (int jj = 0; jj < imgData[ii].size(); jj++)
				{
					cur_I_se[ii][jj] = &(imgData[ii][jj]->image);
					if (!cur_I_se[ii][jj]->load_valid_image)
					{
						read_all = false;
						break;
					}
					cur_I_se[ii][jj]->copy_fftwplan(Ref_image);
				}
			}
			if (!read_all)
			{
				continue;
			}
			if (cal_number == 0)
			{
				revi_thread->re_set_rate();
				time_zero = imgData[0][0]->time;
			}
			has_used_s1 = true;
			long long time_echo = 0;
			long long time_cos = 0;
			auto e1 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s1;
			auto s2 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
			std::vector<std::vector<DIC_Result_3D_struct_point>> point_result_vec;
			DIC::DIC_algorithm::calculation_3D_global_point_vector(Ref_image,
				cur_I_se,
				Calibration_params_vec,
				View_number,
				sind_points_for_Cal,
				&point_result,
				&point_result_vec,
				Parm_for_Cal,
				false,
				&time_echo,
				&time_cos);

			for (int dicn = 0; dicn < View_number; dicn++)
			{
				last_image[dicn] = cur_I_se[dicn].back()->cv_mat;
			}

			long long time_all_now = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
			auto e2 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s2;
			auto s3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();

			int vliad_ns = 0;
			for (int psc = 0; psc < point_result_vec[0].size(); psc++)
			{
				vliad_ns = 0;
				for (int cs = 0; cs < point_cal.size(); cs++)
				{
					if (!exist_result[cs] && point_result_vec[point_index[cs]][psc].valid)
					{
						ref_result[cs] = point_result_vec[point_index[cs]][psc].Cur_xyz;
						exist_result[cs] = true;
					}
					if (point_result_vec[point_index[cs]][psc].valid)
					{

						auto P_TEMP = Point_3D_struct_d(point_result_vec[point_index[cs]][psc].Cur_xyz.x
							, point_result_vec[point_index[cs]][psc].Cur_xyz.y
							, point_result_vec[point_index[cs]][psc].Cur_xyz.z
							, point_result_vec[point_index[cs]][psc].Cur_xyz.x - ref_result[cs].x
							, point_result_vec[point_index[cs]][psc].Cur_xyz.y - ref_result[cs].y
							, point_result_vec[point_index[cs]][psc].Cur_xyz.z - ref_result[cs].z
							, sqrt((point_result_vec[point_index[cs]][psc].Cur_xyz.x - ref_result[cs].x) * (point_result_vec[point_index[cs]][psc].Cur_xyz.x - ref_result[cs].x)
								+ (point_result_vec[point_index[cs]][psc].Cur_xyz.y - ref_result[cs].y) * (point_result_vec[point_index[cs]][psc].Cur_xyz.y - ref_result[cs].y)
								+ (point_result_vec[point_index[cs]][psc].Cur_xyz.z - ref_result[cs].z) * (point_result_vec[point_index[cs]][psc].Cur_xyz.z - ref_result[cs].z))
							, ((float)imgData[0][psc]->time - (float)time_zero) / 1000000);

						for (int dicn = 0; dicn < MAX_DIC_VIEW; dicn++)
						{
							P_TEMP.x_view[dicn] = point_result_vec[point_index[cs]][psc].View[dicn].Cur_pixel.x;
							P_TEMP.y_view[dicn] = point_result_vec[point_index[cs]][psc].View[dicn].Cur_pixel.y;
						}
						Cal_for_point[cs].push_back(P_TEMP);
						vliad_ns++;
					}
					else
					{
						Cal_for_point[cs].push_back(Point_3D_struct_d());
					}
				}
				for (int cs = 0; cs < line_cal.size(); cs++)
				{
					if (!exist_result_line[cs]
						&& point_result[linet_index[cs][0]].valid
						&& point_result[linet_index[cs][1]].valid)
					{

						double dx = point_result[linet_index[cs][0]].Cur_xyz.x - point_result[linet_index[cs][0]].Cur_xyz.x;
						double dy = point_result[linet_index[cs][0]].Cur_xyz.y - point_result[linet_index[cs][0]].Cur_xyz.y;
						double dz = point_result[linet_index[cs][0]].Cur_xyz.z - point_result[linet_index[cs][0]].Cur_xyz.z;

						double thetax = -atan2(dx, dy) * 180.0 / M_PI;
						double thetay = -atan2(dy, dz) * 180.0 / M_PI;
						double thetaz = -atan2(dx, dz) * 180.0 / M_PI;

						double length = sqrt(dx * dx + dy * dy + dz * dz);

						ref_result_line[cs].l = length;
						ref_result_line[cs].thetax = thetax;
						ref_result_line[cs].thetay = thetay;
						ref_result_line[cs].thetaz = thetaz;

						exist_result_line[cs] = true;
						ref_result_line_thetax[cs] = thetax;
						ref_result_line_theta_dx[cs] = 0;
						ref_result_line_thetax[cs] = thetay;
						ref_result_line_theta_dy[cs] = 0;
						ref_result_line_thetax[cs] = thetaz;
						ref_result_line_theta_dz[cs] = 0;
					}

					std::vector<float> index_x_for_re_vec[MAX_DIC_VIEW];
					std::vector<float> index_y_for_re_vec[MAX_DIC_VIEW];
					float l_for_re_vec;
					float dl_for_re_vec;
					float thetax_for_re_vec;
					float dthetax_for_re_vec;
					float thetay_for_re_vec;
					float dthetay_for_re_vec;
					float thetaz_for_re_vec;
					float dthetaz_for_re_vec;

					for (int ps = 0; ps < 2; ps++)
					{
						if (point_result[linet_index[cs][ps]].valid)
						{
							for (int dicn = 0; dicn < MAX_DIC_VIEW; dicn++)
							{
								index_x_for_re_vec[dicn].push_back(point_result[linet_index[cs][ps]].View[dicn].Cur_pixel.x);
								index_y_for_re_vec[dicn].push_back(point_result[linet_index[cs][ps]].View[dicn].Cur_pixel.y);
							}
						}
						else
						{
							for (int dicn = 0; dicn < MAX_DIC_VIEW; dicn++)
							{
								index_x_for_re_vec[dicn].push_back(NAN);
								index_y_for_re_vec[dicn].push_back(NAN);
							}
						}
					}
					if (point_result[linet_index[cs][0]].valid
						&& point_result[linet_index[cs][1]].valid)
					{
						double dx = point_result[linet_index[cs][1]].Cur_xyz.x - point_result[linet_index[cs][0]].Cur_xyz.x;
						double dy = point_result[linet_index[cs][1]].Cur_xyz.y - point_result[linet_index[cs][0]].Cur_xyz.y;
						double dz = point_result[linet_index[cs][1]].Cur_xyz.z - point_result[linet_index[cs][0]].Cur_xyz.z;

						double cur_thetax = -atan2(dx, dy) * 180.0 / M_PI;
						double cur_thetay = -atan2(dy, dz) * 180.0 / M_PI;
						double cur_thetaz = -atan2(dx, dz) * 180.0 / M_PI;
						double l_npw = sqrt(dx * dx + dy * dy + dz * dz);
						double dthetax = cur_thetax - ref_result_line_thetax[cs];
						double dthetay = cur_thetay - ref_result_line_thetay[cs];
						double dthetaz = cur_thetaz - ref_result_line_thetaz[cs];
						while (dthetax > 180) dthetax -= 360;
						while (dthetax < -180) dthetax += 360;
						dthetax += ref_result_line_theta_dx[cs];

						while (dthetay > 180) dthetay -= 360;
						while (dthetay < -180) dthetay += 360;
						dthetay += ref_result_line_theta_dy[cs];

						while (dthetaz > 180) dthetaz -= 360;
						while (dthetaz < -180) dthetaz += 360;
						dthetaz += ref_result_line_theta_dz[cs];
						l_for_re_vec = l_npw;
						dl_for_re_vec = (l_npw - ref_result_line[cs].l) / ref_result_line[cs].l;
						thetax_for_re_vec = ref_result_line[cs].thetax + dthetax;
						thetay_for_re_vec = ref_result_line[cs].thetay + dthetay;
						thetaz_for_re_vec = ref_result_line[cs].thetaz + dthetaz;
						dthetax_for_re_vec = dthetax;
						dthetay_for_re_vec = dthetay;
						dthetaz_for_re_vec = dthetaz;
					}
					else
					{
						l_for_re_vec = NAN;
						dl_for_re_vec = NAN;
						thetax_for_re_vec = NAN;
						thetay_for_re_vec = NAN;
						thetaz_for_re_vec = NAN;
						dthetax_for_re_vec = NAN;
						dthetay_for_re_vec = NAN;
						dthetaz_for_re_vec = NAN;
					}

					auto PL_TEMP = Point_3D_struct_line(l_for_re_vec, thetax_for_re_vec, thetay_for_re_vec
						, thetaz_for_re_vec, dl_for_re_vec, dthetax_for_re_vec, dthetay_for_re_vec, dthetaz_for_re_vec
						, ((float)imgData[0][psc]->time - (float)time_zero) / 100000000.0);

					for (int ps = 0; ps < 2; ps++)
					{
						for (int dicn = 0; dicn < MAX_DIC_VIEW; dicn++)
						{
							PL_TEMP.index_x[ps][dicn] = index_x_for_re_vec[dicn][ps];
							PL_TEMP.index_y[ps][dicn] = index_y_for_re_vec[dicn][ps];
						}
					}
					Cal_for_line[cs].push_back(PL_TEMP);
				}
			}
			auto e3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s3;
			speed_curr = ((float)(vliad_ns)) / (((float)(e1 + e2 + e3)) / 1000.0 / 1000.0) / 1000.0;
			e1_time_curr = e1;
			e2_time_curr = e2;
			e3_time_curr = e3;
			e1_time_curr_all += e1_time_curr;
			e2_time_curr_all += e2_time_curr;
			points_inline_curr = (vliad_ns);
			points_inline_curr_all += points_inline_curr;
			icgn_time_curr = time_cos;
			icgn_time_curr_all += icgn_time_curr;
			if ((time_all_now - time_all_now_bf) > 200 * 1000)
			{
				QString time_label;
				time_all_now_bf = time_all_now;
				long long diff = time_all_now - time_all_begin; // 时间差（毫秒）
				long long seconds = diff / 1000000; // 转换为秒

				long long hours = seconds / 3600;
				long long minutes = (seconds % 3600) / 60;
				long long secs = seconds % 60;

				if (hours > 0) {
					time_label = QString("%1h:%2m:%3s").arg(hours).arg(minutes, 2, 10, QChar('0')).arg(secs, 2, 10, QChar('0'));
				}
				else if (minutes > 0) {
					time_label = QString("%1m:%2s").arg(minutes).arg(secs, 2, 10, QChar('0'));
				}
				else {
					time_label = QString("%1s").arg(secs);
				}
				emit send_using_time(time_label);
				if (speed_curr > 1)
				{
					emit send_speed(QString::number(speed_curr, 'f', 1) + "Kpoi/second");
				}
				else
				{
					emit send_speed(QString::number(speed_curr * 1000, 'f', 1) + "poi/second");
				}
				e3 = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count() - s3;
				e3_time_curr = e3;
				emit send_speed_inf(tr("Points Count:") + QString::number(points_inline_curr) + "\n"
					+ tr("Pre-Process(load data):") + QString::number((float)e1_time_curr / 1000, 'f', 2) + "ms\n"
					+ tr("All-Cal(Interp/Search/ICGN/Copy):") + QString::number((float)e2_time_curr / 1000, 'f', 2) + "ms\n"
					+ tr(":INCLUDING-ICGN:") + QString::number(icgn_time_curr) + "ms\n"
					+ tr("Save:") + QString::number((float)e3_time_curr / 1000, 'f', 2) + "ms");
				emit send_current_points_result_3d(Cal_for_point, Cal_for_line, last_image);
				
				for (int cs = 0; cs < Cal_for_point.size(); cs++)
				{
					Cal_for_point[cs].clear();
				}
				for (int cs = 0; cs < Cal_for_line.size(); cs++)
				{
					Cal_for_line[cs].clear();
				}
			}
			e3_time_curr_all += e3_time_curr;
			cal_number++;
			revi_thread->advance_all(cur_I_se[0].size());
			cur_index++;
		}
		long long time_all_now = std::chrono::duration_cast<std::chrono::microseconds>(std::chrono::system_clock::now().time_since_epoch()).count();
		QString time_label;
		time_all_now_bf = time_all_now;
		long long diff = time_all_now - time_all_begin; // 时间差（毫秒）
		long long seconds = diff / 1000000; // 转换为秒

		long long hours = seconds / 3600;
		long long minutes = (seconds % 3600) / 60;
		long long secs = seconds % 60;

		if (hours > 0) {
			time_label = QString("%1h:%2m:%3s").arg(hours).arg(minutes, 2, 10, QChar('0')).arg(secs, 2, 10, QChar('0'));
		}
		else if (minutes > 0) {
			time_label = QString("%1m:%2s").arg(minutes).arg(secs, 2, 10, QChar('0'));
		}
		else {
			time_label = QString("%1s").arg(secs);
		}
		speed_curr = (points_inline_curr_all) / (((float)(e1_time_curr_all + e2_time_curr_all + e3_time_curr_all)) / 1000.0 / 1000.0) / 1000.0;
		if (speed_curr > 1)
		{
			emit send_speed(QString::number(speed_curr, 'f', 1) + "Kpoi/second");
		}
		else
		{
			emit send_speed(QString::number(speed_curr * 1000, 'f', 1) + "poi/second");
		}
		emit send_using_time(time_label);
		points_inline_curr_all = (float)points_inline_curr_all / (float)cal_number;
		emit send_speed_inf(tr("Points Count:") + QString::number(points_inline_curr) + "\n"
			+ tr("Pre-Process(load data):") + QString::number((float)e1_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms\n"
			+ tr("All-Cal(Interp/Search/ICGN/Copy):") + QString::number((float)e2_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms\n"
			+ tr(":INCLUDING-ICGN:") + QString::number((float)icgn_time_curr_all / (float)cal_number, 'f', 1) + "ms\n"
			+ tr("Save:") + QString::number((float)e3_time_curr_all / (float)cal_number / 1000, 'f', 1) + "ms");
		emit send_current_points_result_3d(Cal_for_point, Cal_for_line, last_image);
		
		for (int cs = 0; cs < Cal_for_point.size(); cs++)
		{
			Cal_for_point[cs].clear();
		}
		for (int cs = 0; cs < Cal_for_line.size(); cs++)
		{
			Cal_for_line[cs].clear();
		}
	}
	break;
	default:
	{

	}
	break;
	}
}
void DIC_Qrealtime_3d::set_file(std::vector<QString> Image_files, QStringList filterss, std::vector<QString> Image_file_lasts)
{
	Image_file = Image_files;
	filters = filterss;
	Image_file_last = Image_file_lasts;
}
void DIC_Qrealtime_3d::set_file_list(std::vector<QString>* Image_file_serials)
{
	int min_len = std::numeric_limits<int>::max();
	for (int ii = 0; ii < View_number; ii++)
	{
		min_len = std::min(min_len, (int)Image_file_serials[ii].size());
	}

	for (int ii = 0; ii < View_number; ii++)
	{
		Image_file_serial[ii].assign(Image_file_serials[ii].begin(),
			Image_file_serials[ii].begin() + min_len);
	}
}
void DIC_Qrealtime_3d::set_file_list_msdata(std::vector<size_t>* Image_file_serial_points, std::vector<Image_Struct>* Image_file_serial_structs)
{
	int min_len = std::numeric_limits<int>::max();
	for (int ii = 0; ii < View_number; ii++)
	{
		min_len = std::min(min_len, (int)Image_file_serial_points[ii].size());
	}

	for (int ii = 0; ii < View_number; ii++)
	{
		Image_file_serial_point[ii].assign(Image_file_serial_points[ii].begin(),
			Image_file_serial_points[ii].begin() + min_len);
		Image_file_serial_struct[ii].assign(Image_file_serial_structs[ii].begin(),
			Image_file_serial_structs[ii].begin() + min_len);
	}
}
void DIC_Qrealtime_3d::set_dic_param_list(DIC_Params Parm_for_Cals, DIC::Image2D* Ref_images, DIC::Image3D_Result* result_ref_3ds, std::vector<PointIEx> alloc_maps)
{
	Parm_for_Cal = Parm_for_Cals;
	Ref_image = Ref_images;
	alloc_map = alloc_maps;
	result_ref_3d = new DIC::Image3D_Result();
	*result_ref_3d = *result_ref_3ds;
}
void DIC_Qrealtime_3d::set_calrbration(int Calibration_numbers, Camera_params* Calibration_paramss)
{
	for (int ii = 0; ii < Calibration_numbers; ii++)
	{
		Calibration_params[ii] = Calibration_paramss[ii];
	}
}
void DIC_Qrealtime_3d::set_threads(ImageLoaderThread_camera* revi_threads)
{
	revi_thread = revi_threads;
}
void DIC_Qrealtime_3d::set_sind(std::vector<Sind_struct_3d> sind_points_for_Cals)
{
	sind_points_for_Cal = sind_points_for_Cals;
}
void DIC_Qrealtime_3d::set_points_line(std::vector<PointIEx> point_cals, std::vector<PointIEx_MULTI> line_cals, std::vector<std::vector<PointIEx_MULTI_4>>line_all_cals)
{
	point_cal = point_cals;
	line_cal = line_cals;
	line_all_cal = line_all_cals;
}
void DIC_Qrealtime_3d::Stop()
{
	need_stop = true;
	if (result_now)
	{
		result_now->need_stop = true;
	}
}