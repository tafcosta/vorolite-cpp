/*
 * common_includes.h
 *
 *  Created on: 19 Jan 2025
 *      Author: Tiago Costa (Newcastle University)
 */

#ifndef COMMON_INCLUDES_H_
#define COMMON_INCLUDES_H_

#include <algorithm>
#include <cassert>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include <H5Cpp.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#include "chealpix.h"   // has its own extern "C" guards

#endif /* COMMON_INCLUDES_H_ */
