//
//  SMR_data.h
//  SRM_CPP
//
//  Created by Futao Zhang on 29/06/15.
//  Copyright (c) 2015 Futao Zhang. All rights reserved.
//

#pragma once

#include <string>
#include <unordered_map>
#include <vector>

#include "data/besd/import.h"
#include "data/besd/meta.h"
#include "data/besd/reader.h"
#include "data/besd/transform.h"
#include "data/besd/update.h"
#include "data/genotype/bed_file.hpp"
#include "data/genotype/ld_matrix.hpp"
#include "data/summary/annotation.h"
#include "data/summary/epi_esi_reader.hpp"
#include "data/summary/gwas_reader.hpp"
#include "data/summary/qc_filter.hpp"
#include "infra/mmap_read.hpp"
#include "workflows/e2e_workflow.h"

extern FILE* techeQTLfile;
