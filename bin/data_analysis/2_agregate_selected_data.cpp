#include <iostream>
#include <string>
#include <vector>
#include "functions.h"

using namespace std;

int main (){
    string single_series_dir       = "/home/kacper/MuonDensityMapping/bin/data_analysis/output/single_series";
    string selected_series_dir     = "/home/kacper/MuonDensityMapping/bin/data_analysis/output/selected_series";
    string single_rotation_dir     = "/home/kacper/MuonDensityMapping/bin/data_analysis/output/single_rotation";
    string selected_rotations_dir  = "/home/kacper/MuonDensityMapping/bin/data_analysis/output/selected_rotations";
    string selected_rot_series_dir = "/home/kacper/MuonDensityMapping/bin/data_analysis/output/selected_rot_series";

    aggregate_coincidence({1, 2, 3, 4, 5, 6, 7}, single_series_dir, selected_series_dir);
    aggregate_rotations(7, "1-11", single_rotation_dir, selected_rotations_dir);
    //aggregate_rotations(9, "1-13", single_rotation_dir, selected_rotations_dir);

    string coincidence_type = "3_4f"; // Change this to the desired coincidence type

    sum_files({
         selected_series_dir + "/series_1_2_3_4_5_7/coin_" + coincidence_type + ".txt",
         selected_rotations_dir + "/rotations_7_1-11/coin_" + coincidence_type + ".txt",
         //selected_rotations_dir + "/rotations_9_1-13/coin_" + coincidence_type + ".txt"
     }, selected_rot_series_dir + "/series_1_2_3_4_5_6_7-1-11" + coincidence_type + ".txt");

    return 0;
}