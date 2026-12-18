#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <filesystem>
#include "functions.h"

using namespace std;

int main (){

    const int START = 1;   // from which data file to start
    const int END   = 11;  // where to finish

    for (int i = START; i <= END; ++i) {

        // Input folder must exist (data placed manually)
        string input_data =             "/home/kacper/MuonDensityMapping/bin/data_analysis/input/dane_" + to_string(i) + ".log";

        // Paths for whole-series analysis
        string output_angle_path =      "/home/kacper/MuonDensityMapping/bin/data_analysis/output/single_series/dane_" + to_string(i);
        string output_raw_path =        output_angle_path + "/angles_raw_" + to_string(i) + ".txt";
        string output_processed_path =  output_angle_path + "/processed/" + "coin_" + to_string(i);
        string output_angles_file =     output_angle_path + "/angles_processed_" + to_string(i) + ".txt";

        // Paths for single-rotation analysis
        string output_single_rotation = "/home/kacper/MuonDensityMapping/bin/data_analysis/output/single_rotation";
        string output_rotation_series = output_single_rotation + "/" + to_string(i) + "_series";
        string output_rotation_path =   output_rotation_series + "/rot_" + to_string(i);

        folder_managment(output_angle_path);
        folder_managment(output_angle_path + "/processed");
        folder_managment(output_single_rotation);
        folder_managment(output_rotation_series);
        //folder_managment(output_rotation_series + "/rot_");

        // 1. excavate only necessary data
        output_data(input_data, output_raw_path);

        // 2. assign to each line angles in degrees
        time_to_angle(output_raw_path);

        // 3. delete blocks where angles are below 0 or above 180
        delete_wrong_angles(output_raw_path, output_angles_file);

        // 4. generating coincidences for the whole series
        coincidence(output_angles_file, output_processed_path + "_234f.txt", "234f");
        coincidence(output_angles_file, output_processed_path + "_2.txt", "2");

        coincidence(output_angles_file, output_processed_path + "_2-12.txt", "101111");
        coincidence(output_angles_file, output_processed_path + "_2-13.txt", "110111");
        coincidence(output_angles_file, output_processed_path + "_2-23.txt", "111011");
        coincidence(output_angles_file, output_processed_path + "_2-24.txt", "111101");

        coincidence(output_angles_file, output_processed_path + "_3.txt", "3");
        coincidence(output_angles_file, output_processed_path + "_3f.txt", "3f");
        coincidence(output_angles_file, output_processed_path + "_4.txt", "4");
        coincidence(output_angles_file, output_processed_path + "_3_4.txt", "3_4");
        coincidence(output_angles_file, output_processed_path + "_3_4f.txt", "3_4f");

        // 5. generating coincidences for single rotations
        single_rotation_coincidence(output_angles_file, output_rotation_path + "_234f", "234f");
        single_rotation_coincidence(output_angles_file, output_rotation_path + "_2", "2");

        single_rotation_coincidence(output_angles_file, output_rotation_path + "_2-12", "101111");
        single_rotation_coincidence(output_angles_file, output_rotation_path + "_2-13", "110111");
        single_rotation_coincidence(output_angles_file, output_rotation_path + "_2-23", "111011");
        single_rotation_coincidence(output_angles_file, output_rotation_path + "_2-24", "111101");

        single_rotation_coincidence(output_angles_file, output_rotation_path + "_3", "3");
        single_rotation_coincidence(output_angles_file, output_rotation_path + "_3f", "3f");
        single_rotation_coincidence(output_angles_file, output_rotation_path + "_4", "4");
        single_rotation_coincidence(output_angles_file, output_rotation_path + "_3_4", "3_4");
        single_rotation_coincidence(output_angles_file, output_rotation_path + "_3_4f", "3_4f");

    }

    return 0;
}