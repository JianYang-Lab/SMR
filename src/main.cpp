//  SMR.cpp
//  SRM_CPP
//
//  Created by Futao Zhang on 29/06/15.
//  Copyright (c) 2015 Futao Zhang. All rights reserved.
//  Modified by fanghl in 20210511

#include "cli/option_parser.hpp"

#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <exception>
#include <iostream>
#include <string>

#if defined(__linux__) || defined(__APPLE__)
#include <unistd.h>
#endif

#include <spdlog/spdlog.h>

#include "config.h"

std::string get_os_name() {
#ifdef _WIN32
  return "Windows";
#elif __linux__
  return "Linux";
#elif __APPLE__ || __MACH__
  return "MacOS";
#else
  return "Other";
#endif
}

int main(int argc, char** argv) {
  std::ios::sync_with_stdio(false);
  std::cin.tie(nullptr);
  std::cout << "*******************************************************************" << std::endl;
  std::cout << "* SMR (Summary-data-based Mendelian Randomization)" << std::endl;
  std::cout << "* Version " << SMR_VERSION << " " << get_os_name().c_str() << std::endl;
#if defined __linux && __GNUC__
  std::cout << "* Build at " << __DATE__ << " " << __TIME__ << ", by GCC " << __GNUC__ << "." << __GNUC_MINOR__
            << std::endl;
#endif
  std::cout << "* (C) 2015-present, Yang Lab, Westlake University" << std::endl;
  std::cout << "* Please report bugs to Jian Yang jian.yang@westlake.edu.cn" << std::endl;
  std::cout << "* MIT License" << std::endl;
  std::cout << "*******************************************************************" << std::endl;

  spdlog::set_pattern("%v");

  long int time_used = 0, start = time(nullptr);
  time_t curr = time(nullptr);
  char timeStr[100];  // 根据需要调整缓冲区大小
  // 自定义时间格式
  strftime(timeStr, sizeof(timeStr), "%H:%M:%S %Z on %a %b %d %Y", localtime(&curr));
  printf("Analysis started at %s. \n", timeStr);

  char hostname[256];
  if (gethostname(hostname, sizeof(hostname)) == 0) {
    printf("Hostname: %s\n", hostname);
  }

  FLAGS_VALID_CK(argc, argv);

  std::cout << "\nOptions:" << std::endl;

  try {
    smr::cli::run(argc, argv);
  } catch (const std::exception& err_msg) {
    std::cerr << "\n" << err_msg.what() << std::endl;
    return EXIT_FAILURE;
  }

  curr = time(nullptr);
  time_used = time(nullptr) - start;
  printf("\nAnalysis finished: %s \nComputational time: %ld:%ld:%ld\n", ctime(&curr), time_used / 3600,
         (time_used % 3600) / 60, time_used % 60);
  return 0;
}
