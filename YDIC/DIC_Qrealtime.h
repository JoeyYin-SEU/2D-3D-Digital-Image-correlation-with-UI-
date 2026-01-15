#pragma once

#include <QThread>
#include <QCoreApplication>

#include "DIC_algorithm.h"
#include <omp.h>
#include <QFuture>
#include <QFutureWatcher>
#include <QEventLoop>
#include "../ImageProcess/IP_feature_annotation.h"
#include <unordered_set>

#define LOAD_RING 3

Q_DECLARE_METATYPE(std::shared_ptr<unsigned char>)

class Save_2dThread : public QThread {
	Q_OBJECT

public:
	Save_2dThread(int read_data_modes);
	~Save_2dThread();
	std::vector<int> index_list;
	bool need_stop = false;
	bool save_fail = false;;
protected:
	void run() override;

private:
	int read_data_mode = 0;
	std::vector<Image_Struct> im_st;
	std::vector<size_t> point;
	std::vector<QString> save_path_list;
	std::vector<int> interval_list;
	std::vector<QString> name_list;
	std::vector< DIC::Image2D_Result*> result_list;
	void convert_simple_result_2D(std::vector<DIC_Result_2D_struct*> result, DIC_Simple_Result_2D_struct* result_sim, int wid, int hei, int inter);

public:
	void get_save_2d_result(QString save_path, int index, QString name, DIC::Image2D_Result* result, int interval
		, size_t points = 0, Image_Struct im_sts = Image_Struct());
};

class Save_3dThread : public QThread {
	Q_OBJECT

public:
	Save_3dThread(int read_data_modes, int View_numbers);
	~Save_3dThread();
	std::vector<int> index_list;
	bool need_stop = false;
	bool save_fail = false;;
protected:
	void run() override;

private:
	int read_data_mode = 0;
	int View_number = 0;
	std::vector<std::vector<Image_Struct>> im_st;
	std::vector<std::vector<size_t>> point;
	std::vector<QString> save_path_list;
	std::vector<int> interval_list;
	std::vector<std::vector<QString>> name_list;
	std::vector<DIC::Image3D_Result*> result_list;
	void convert_simple_result_3D(std::vector<DIC_Result_3D_struct*> result, DIC_Simple_Result_3D_struct* result_sim, int wid, int hei, int inter);

public:
	void get_save_3d_result(QString save_path, int index, std::vector<QString> name, DIC::Image3D_Result* result, int interval,
		std::vector<size_t> points = {}, std::vector<Image_Struct> im_sts = {});
};
struct ImageData {
	QString path;
	DIC::Image2D image;
	long long time;
};
class ImageLoaderThread : public QThread {
	Q_OBJECT

public:
	ImageLoaderThread(const std::vector<QString> imageLists, int read_data_modes
		, std::vector<size_t> imageList_points = {}, std::vector<Image_Struct> imageList_structs = {});
	~ImageLoaderThread();

	std::shared_ptr<ImageData> getCurrentImage(); // 获取当前图像
	void advance();                               // 消费者调用，标记当前位置已读
	void stop();                                  // 停止线程

protected:
	void run() override;

private:
	const std::vector<QString> imageList;
	const std::vector<size_t> imageList_point;
	const std::vector<Image_Struct> imageList_struct;
	std::vector<std::shared_ptr<ImageData>> buffer;
	std::vector<bool> valid_flags;

	size_t write_index = 0;
	size_t read_index = 0;
	size_t total_loaded = 0;

	int read_data_mode = 0;
	std::atomic<bool> stopped = false;
};

class ImageLoaderThread_multiview : public QThread {
	Q_OBJECT

public:
	ImageLoaderThread_multiview(const std::vector<QString>* imageLists, int view_nums
		, int read_data_modes, std::vector<size_t>* imageList_points = nullptr, std::vector<Image_Struct>* imageList_structs = nullptr);
	~ImageLoaderThread_multiview();

	std::vector<std::shared_ptr<ImageData>> getCurrentImage(); // 获取当前图像
	void advance();                                            // 消费者调用，标记当前位置已读
	void stop();                                               // 停止线程

protected:
	void run() override;

private:
	std::vector<QString> imageList[MAX_DIC_VIEW];
	std::vector<size_t> imageList_point[MAX_DIC_VIEW];
	std::vector<Image_Struct> imageList_struct[MAX_DIC_VIEW];
	std::vector<std::shared_ptr<ImageData>> buffer[MAX_DIC_VIEW];

	std::atomic<size_t> write_index{ 0 };
	std::atomic<size_t> read_index{ 0 };

	int read_data_mode = 0;
	std::atomic<bool> valid_flags[LOAD_RING];
	std::atomic<bool> stopped{ false };
	std::atomic<size_t> total_loaded{ 0 };

	int view_num = 1;
};

class ImageLoaderThread_update : public QThread {
	Q_OBJECT

public:
	ImageLoaderThread_update(const QString& folderPath, const int& read_data_modes, const QStringList& filter, QString& Image_file_lasts);
	~ImageLoaderThread_update();

	std::shared_ptr<ImageData> getCurrentImage(); // 获取当前图像（非阻塞）
	void advance();                               // 标记当前图像已使用
	void stop();                                  // 停止线程

protected:
	void run() override;

private:
	int read_data_mode = 0;
	QString folderPath;
	QStringList filters;
	QString lastLoadedFile;

	std::vector<std::shared_ptr<ImageData>> buffer;
	std::atomic<bool> valid_flags[LOAD_RING];

	std::atomic<size_t> write_index{0};
	std::atomic<size_t> read_index{ 0 };

	std::atomic<bool> stopped{ false };
};
class ImageLoaderThread_update_multiview : public QThread {
	Q_OBJECT

public:
	ImageLoaderThread_update_multiview(const std::vector<QString>& folderPaths, const int& read_data_modes,
		const QStringList& filters,
		std::vector<QString>& lastLoadedFiles,
		int viewNum);
	~ImageLoaderThread_update_multiview();

	std::vector<std::shared_ptr<ImageData>> getCurrentImage(); // 获取一组图像（非阻塞）
	void advance();                                            // 标记图像已消费
	void stop();                                               // 停止线程

protected:
	void run() override;

private:
	int read_data_mode = 0;
	std::vector<QString> folderPaths;
	QStringList filters;
	std::vector<QString> lastLoadedFiles;

	std::vector<std::shared_ptr<ImageData>> buffer[MAX_DIC_VIEW];

	std::atomic<bool> valid_flags[LOAD_RING];
	std::atomic<size_t> write_index{ 0 };
	std::atomic<size_t> read_index{ 0 };
	std::atomic<bool> stopped{ false };

	int view_num = 1;
};

class ImageLoaderThread_camera : public QThread {
	Q_OBJECT

public:
	ImageLoaderThread_camera(int maxview_nows, int load_rings);
	~ImageLoaderThread_camera();

	std::shared_ptr<ImageData> getCurrentImage_once(int camera_view); 
	void advance_once(int camera_view);
	std::vector<std::shared_ptr<ImageData>>  getCurrentImage(int camera_view, int max_get_number);  
	void advance(int camera_view, int step);

	std::vector<std::shared_ptr<ImageData>> getCurrentImage_all_once();
	void advance_all_once();
	void advance_all(int step);
	std::vector<std::vector<std::shared_ptr<ImageData>>> getCurrentImages_all(int max_get_number);



	void stop();                                                  
	float get_rate();                                             
	float get_pressure();                                          
	void re_set_rate();                                           
                                       

protected:
	void run() override;

private slots:
	void receive_image_for_cal(int cam_index, long long time, int width, int height, Image_Struct imag_infos, std::shared_ptr<unsigned char> pData);

private:
	void loop_sleep(int msec);
	int load_ring = LOAD_RING;
	int maxview_now = 1;
	bool stopped = false;
	bool has_stopped = false;

	struct SLOT_DATA {
		std::shared_ptr<ImageData> image;
		std::atomic<bool> valid{ false };
		std::atomic<bool> in_use{ false };
	};

	struct RingBuffer {
		SLOT_DATA* DATA_THREAD=nullptr;
		std::atomic<size_t> write_index{ 0 };
		std::atomic<size_t> read_index{ 0 };
	};

	RingBuffer ring_buffers[MAX_DIC_VIEW];

	std::atomic<long long> pass_cout{ 0 };
	std::atomic<long long> fail_cout{ 0 };

};

class DIC_Qrealtime_2d  : public QThread
{
	Q_OBJECT

public:
	//cal_mode: 
	//0:文件夹内读图
	//1:文件夹内图像更新
	//2:内存给图
	//0:文件夹内读图-点线模式
	//1:文件夹内图像更新-点线模式
	//2:内存给图-点线模式
	DIC_Qrealtime_2d(QString save_paths, int data_read_modes, int cal_modes = 0, int cocurrent_numbers = 1, bool need_saves = true);
	~DIC_Qrealtime_2d();
	void set_file_list(std::vector<QString> Image_file_serials);
	void set_file_list_msdata(std::vector<size_t> Image_file_serial_points, std::vector<Image_Struct> Image_file_serial_structs);
	void set_file(QString Image_files, QStringList filterss, QString Image_file_lasts);
	void set_dic_param_list(DIC_Params Parm_for_Cals, DIC::Image2D* Ref_images, DIC::Image2D* cur_Is, DIC::Image2D_Result* result_refs, std::vector<PointIEx> alloc_maps);
	void set_calrbration(int Calibration_numbers, Camera_params* Calibration_paramss);
	void set_sind(std::vector<Sind_struct> sind_points_for_Cals);
	void set_points_line(std::vector<PointIEx> point_cals, std::vector<PointIEx_MULTI> line_cals, std::vector<std::vector<PointIEx_MULTI_4>>line_all_cals);
	void set_threads(ImageLoaderThread_camera* revi_threads);
	void Stop();
protected:
    void run() override;
private:
	void copybefore_result(DIC::Image2D_Result* Before_mat, DIC::Image2D_Result* now_mat);
	ImageLoaderThread_camera* revi_thread;
	QString save_path;
	int cal_mode = 0;
	int data_read_mode = 0;
	bool need_save = true;
	bool need_stop = false;
	std::vector<QString> Image_file_serial;
	std::vector<size_t> Image_file_serial_point;
	std::vector<Image_Struct> Image_file_serial_struct;
	QString Image_file;
	DIC_Params Parm_for_Cal;
	DIC::Image2D* Ref_image = NULL;
	DIC::Image2D* cur_I = NULL;
	std::vector<PointIEx> alloc_map;
	DIC::Image2D_Result* result_ref = NULL;
	DIC::Image2D_Result* result_now = NULL;
	int cocurrent_number = 1;
	int Calibration_number = 0;
	Camera_params Calibration_params[MAX_DIC_VIEW];
	std::vector<Sind_struct> sind_points_for_Cal;
	QStringList filters;
	QString Image_file_last;
	std::vector<PointIEx> point_cal;
	std::vector<PointIEx_MULTI> line_cal;
	std::vector<std::vector<PointIEx_MULTI_4>> line_all_cal;

signals:
	void send_error_map(QString str);
	void send_using_time(QString str);
	void send_speed(QString str);
	void send_speed_inf(QString str);
	void send_current_result(int index, DIC::Image2D_Result cur_result, std::vector<std::vector<std::vector<Point_2D_struct_line_all>>> line_result, cv::Mat cur_image);
	void send_current_points_result(std::vector<std::vector<Point_2D_struct_d>> Cal_for_point
		, std::vector<std::vector<Point_2D_struct_line>> Cal_for_line, cv::Mat cur_image);
};


class DIC_Qrealtime_3d : public QThread
{
	Q_OBJECT

public:
	//cal_mode: 
	//0:文件夹内读图
	//1:文件夹内图像更新
	//2:内存给图
	//0:文件夹内读图-点线模式
	//1:文件夹内图像更新-点线模式
	//2:内存给图-点线模式
	DIC_Qrealtime_3d(QString save_paths, int View_numbers, int data_read_modes, int cal_modes = 0, int cocurrent_numbers = 1, bool need_saves = true);
	~DIC_Qrealtime_3d();
	void set_file_list(std::vector<QString>* Image_file_serials);
	void set_file_list_msdata(std::vector<size_t>* Image_file_serial_points, std::vector<Image_Struct>* Image_file_serial_structs);
	void set_file(std::vector<QString> Image_files, QStringList filterss, std::vector<QString> Image_file_lasts);
	void set_dic_param_list(DIC_Params Parm_for_Cals, DIC::Image2D* Ref_images, DIC::Image3D_Result* result_ref_3ds, std::vector<PointIEx> alloc_maps);
	void set_calrbration(int Calibration_numbers, Camera_params* Calibration_paramss);
	void set_sind(std::vector<Sind_struct_3d> sind_points_for_Cals);
	void set_points_line(std::vector<PointIEx> point_cals, std::vector<PointIEx_MULTI> line_cals, std::vector<std::vector<PointIEx_MULTI_4>>line_all_cals);
	void set_threads(ImageLoaderThread_camera* revi_threads);
	void Stop();
protected:
	void run() override;
private:
	void copybefore_3dresult(DIC::Image3D_Result* Before_mat, DIC::Image3D_Result* now_mat);
	ImageLoaderThread_camera* revi_thread;
	QString save_path;
	int cal_mode = 0;
	int data_read_mode = 0;
	bool need_save = true;
	bool need_stop = false;
	std::vector<QString> Image_file_serial[MAX_DIC_VIEW];
	std::vector<size_t> Image_file_serial_point[MAX_DIC_VIEW];
	std::vector<Image_Struct> Image_file_serial_struct[MAX_DIC_VIEW];
	std::vector<QString> Image_file;
	DIC_Params Parm_for_Cal;
	DIC::Image2D* Ref_image = NULL;
	DIC::Image2D* cur_I = NULL;
	std::vector<PointIEx> alloc_map;
	DIC::Image3D_Result* result_ref_3d = NULL;
	DIC::Image3D_Result* result_now = NULL;

	int cocurrent_number = 1;
	int Calibration_number = 0;
	int View_number = 0;
	Camera_params Calibration_params[MAX_DIC_VIEW];
	std::vector<Sind_struct_3d> sind_points_for_Cal;
	QStringList filters;
	std::vector<QString> Image_file_last;
	std::vector<PointIEx> point_cal;
	std::vector<PointIEx_MULTI> line_cal;
	std::vector<std::vector<PointIEx_MULTI_4>> line_all_cal;

signals:
	void send_error_map(QString str);
	void send_using_time(QString str);
	void send_speed(QString str);
	void send_speed_inf(QString str);
	void send_current_result_3d(int index, DIC::Image3D_Result cur_result, std::vector<std::vector<std::vector<Point_3D_struct_line_all>>> line_result, cv::Mat cur_image);
	void send_current_points_result_3d(std::vector<std::vector<Point_3D_struct_d>> Cal_for_point
		, std::vector<std::vector<Point_3D_struct_line>> Cal_for_line, std::vector<cv::Mat> cur_image);
};
