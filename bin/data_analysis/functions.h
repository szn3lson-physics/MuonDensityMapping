#pragma once
#include <string>
#include <vector>

std::string read_line(int position, int line_size, std::string line);
std::string read_binary_string(int position, int line_size, std::string line);
int read_bit(int position, int line_size, std::string line);
int read_int(int position, int line_size, std::string line);
long long read_long_long(int position, int line_size, std::string line);

void folder_managment(std::string folder);
void output_data(std::string file_data, std::string file_angles);
void time_to_angle(const std::string& file_angles);
void time_per_angle(std::string file_angles, std::string file_time_output);
void delete_wrong_angles(std::string file_angles, std::string file_angles_processed);

void save_to_file(std::string filepath, double time_array[], long long count_array[]);
std::string vec_to_string(const std::vector<int>& v);

bool match_coincidence(const std::string& coin, const std::string& type);
void coincidence(std::string file_angles, std::string file_coincidence, std::string type);
void single_rotation_coincidence(std::string file_angles, std::string file_prefix, std::string type);

std::vector<int> parse_ranges(const std::string& input);
std::string get_safe_filename(std::string input);

void sum_files(std::vector<std::string> input_files, std::string output_file);
void sum_files(std::string file1, std::string file2, std::string output_file);

void aggregate_coincidence(std::vector<int> target_series, std::string input_base_dir, std::string file_coincidence, std::string suffix);
void aggregate_coincidence(std::vector<int> target_series, std::string single_series_dir, std::string selected_series_dir);

void aggregate_rotations(int series_id, std::string rotations_str, std::string input_base_dir, std::string file_coincidence, std::string label);
void aggregate_rotations(int series_id, std::string rotations_str, std::string single_rotation_dir, std::string selected_rotations_dir);
