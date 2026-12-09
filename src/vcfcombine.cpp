/*
    vcflib C++ library for parsing and manipulating VCF files

    Copyright © 2010-2020 Erik Garrison
    Copyright © 2020      Pjotr Prins

    This software is published under the MIT License. See the LICENSE file.
*/

#include "Variant.h"
#include <getopt.h>
#include <optional>
#include <utility>
#include "gpatInfo.hpp"

using namespace std;
using namespace vcflib;

void printSummary(char** argv) {
    cerr << "usage: " << argv[0] << " [vcf file] [vcf file] ..." << endl
         << endl
         << "Combine VCF files positionally, combining samples when sites and alleles are identical." << endl
         << "Any number of VCF files may be combined.  The INFO field and other columns are taken from" << endl
         << "one of the files which are combined when records in multiple files match.  Alleles must" << endl
         << "have identical ordering to be combined into one record.  If they do not, multiple records" << endl
         << "will be emitted." << endl
         << endl
         << "options:" << endl
         << "    -h --help           This text." << endl
	 << "    -v --version        Print version." << endl
	 << "    -r --region REGION  A region specifier of the form chrN:x-y to bound the merge" << endl;
    cerr << endl << "Type: transformation" << endl << endl;
    exit(1);
}

int main(int argc, char** argv) {

    if (argc < 2) {
        printSummary(argv);
    }

    string region;

    int c;
    while (true) {
        static struct option long_options[] =
        {
            /* These options set a flag. */
            //{"verbose", no_argument,       &verbose_flag, 1},
            {"help"   , no_argument      , 0, 'h'},
	    {"version", no_argument      , 0, 'v'},
            {"region" , required_argument, 0, 'r'},
            {0, 0, 0, 0}
        };
        /* getopt_long stores the option index here. */
        int option_index = 0;

        c = getopt_long (argc, argv, "vhr:",
                         long_options, &option_index);

        if (c == -1)
            break;

        switch (c) {
	case 'v':
	  {
	    printBasicVersion();
	    exit(0);
	  }
        case 'h':
	  {
            printSummary(argv);
            break;
	  }
        case 'r':
	  {
            region = optarg;
            break;
	  }
        case '?':
	  {
            printSummary(argv);
            exit(1);
            break;
	  }
        default:
            abort ();
        }
    }

    vector<string> sampleNames;
    string randomHeader;
    VariantCallFile* vcf;

    // structure to track ordered variants
    //ChromNameCompare chromCompare;

    using Position = map<VariantCallFile*, Variant*>;
    using Alleles = pair<string, vector<string>>;

    typedef
        map<long int, Position>
        ChromVariants;

    typedef
        map<string, // chrom
            ChromVariants,
            ChromNameCompare>
        VariantsByChromPosFile;

    VariantsByChromPosFile  variantsByChromPosFile;

    VariantCallFile* firstVCF = NULL;
    VCFHeader vcf_header;
    for (int i = optind; i != argc; ++i) {
        string inputFilename = argv[i];
        vcf = new VariantCallFile;
        vcf->open(inputFilename);
        if (!vcf->is_open()) {
            cerr << "could not open \"" << inputFilename << "\" exiting" << endl;
            return 1;
        }
        if (!region.empty()) {
            if (!vcf->setRegion(region)) {
                cerr << "could not set region on " << inputFilename << endl;
                delete vcf;
                continue;
            }
        }
        if (vcf->is_open()) {
            Variant* var = new Variant(*vcf);
            if (vcf->getNextVariant(*var)) {
                variantsByChromPosFile[var->sequenceName][var->position][vcf] = var;
                sampleNames.insert(sampleNames.end(), vcf->sampleNames.begin(), vcf->sampleNames.end());
                // the first file is tracked for header generation
            }
            // populate the vcf_header with header_lines from this vcf file
            vector<string> header_lines = split(vcf->vcf_header, "\n");
            if (header_lines.size() > 0)
            {
                // populate the meta information lines
                string column_headers_line;
                for (const auto& meta : header_lines)
                {
                    vcf_header.addMetaInformationLine(meta);
                    if (meta.find("#CHROM") != string::npos) // store the header column position
                    {
                        column_headers_line = meta;
                    }
                }
                if (column_headers_line.size() > 0) // if there are header columns then add them
                {
                    vector<string> header_columns = split(column_headers_line, "\t");
                    for (const auto& column : header_columns)
                    {
                        vcf_header.addHeaderColumn(column);
                    }
                }
            }

            if (firstVCF == NULL) firstVCF = vcf;
        }
    }

    // get sorted, unique samples in all files
    sort(sampleNames.begin(), sampleNames.end());
    sampleNames.erase(unique(sampleNames.begin(), sampleNames.end()), sampleNames.end());

    // now that we've accumulated the sample information we can generate the combined header
    VariantCallFile outputCallFile;
//    string header = firstVCF->headerWithSampleNames(sampleNames);
    string header = vcf_header.getHeaderString();

    outputCallFile.openForOutput(header);

    cout << outputCallFile.header << endl;

    while (!variantsByChromPosFile.empty()) {
        auto chromosome = variantsByChromPosFile.begin();
        ChromVariants& chrom = chromosome->second;
        if (chrom.empty()) {
            variantsByChromPosFile.erase(chromosome);
            continue;
        }

        // Drain the entire position from each input before combining. VCF
        // inputs are ordered by position, but rows tied at a position can
        // arrive in different allele orders.
        auto current = chrom.extract(chrom.begin());
        map<Alleles, map<VariantCallFile*, vector<Variant>>> groups;
        for (const auto& [input, variant] : current.mapped()) {
            bool hasNext;
            do {
                groups[{variant->ref, variant->alt}][input].push_back(*variant);
                hasNext = input->getNextVariant(*variant);
            } while (hasNext && variant->sequenceName == chromosome->first
                     && variant->position == current.key());

            if (hasNext) {
                variantsByChromPosFile[variant->sequenceName][variant->position][input] = variant;
            }
        }

        for (auto& group : groups) {
            // Match repeated copies of the same ordered alleles one by one.
            for (size_t index = 0; ; ++index) {
                optional<Variant> combined;
                for (auto& input : group.second) {
                    auto& variants = input.second;
                    if (index >= variants.size()) {
                        continue;
                    }
                    auto& variant = variants[index];
                    if (!combined) {
                        combined.emplace(std::move(variant));
                        combined->setVariantCallFile(outputCallFile);
                    } else {
                        for (const auto& sample : variant.samples) {
                            combined->samples[sample.first] = sample.second;
                        }
                    }
                }
                if (!combined) {
                    break;
                }
                cout << *combined << endl;
            }
        }
    }

    return 0;

}
