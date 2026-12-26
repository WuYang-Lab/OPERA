// Multi-xQTL plot support by Yang Wu.
#include "OPERA_plot.hpp"
#include "OPERA.h"
#include "workflows/plot.hpp"
#include "analysis/smr/smr_analysis.hpp"
#include "data/besd/reader.h"
#include "data/summary/annotation.h"
#include "data/summary/qc_filter.hpp"
#include "infra/comm_func.hpp"
#include "infra/distributions.hpp"
#include "infra/string_utils.hpp"
#include <fstream>
#include <sys/stat.h>
#ifdef _WIN32
#include <direct.h>
#endif
#include <iostream>
#include <omp.h>

using namespace comm_func;
using namespace distributions;
using namespace string_utils;

namespace smr {
    void plot_xqtl(char* outFileName, char* bFileName,char* gwasFileName, char* eqtlFileName,char* eqtlsmaslstName, double maf,char* indilstName, char* snplstName,double p_hetero,double ld_top,int m_hetero , int opt_hetero,char* indilst2remove, char* snplst2exclde, double p_smr, char* refSNP, int cis_itvl, char* prbname, int prbWind,bool prbwindFlag, int snpchr, char* snprs, char* fromsnprs, char* tosnprs,int snpWind,int fromsnpkb, int tosnpkb,bool snpwindFlag,bool cis_flag, char* geneAnnoName, double pthres_me2esmr,double threshpsmrest,bool new_het_mtd,double threshphet, bool opt, double ld_min, bool sampleoverlap, double pmecs, int minCor,char* targetsnpproblstName, bool enableGwasComments, double heidiskipthresh)
    {
        setNbThreads(opera_runtime.num_threads_);
        if(prbname==NULL) throw std::runtime_error("Error: please input probe to plot by the flag --probe.");
        if(!prbwindFlag) throw std::runtime_error("Error: please input probe window by the flag --probe-wind.");
        if(bFileName == NULL) throw std::runtime_error("Error: please input Plink file by the flag --bfile.");
        if(gwasFileName==NULL) throw std::runtime_error("Error: please input GWAS summary data  by the flag --gwas-summary.");
        if(eqtlFileName==NULL) throw std::runtime_error("Error: please input eQTL summary data  by the flag --eqtl-summary.");
        if(eqtlsmaslstName==NULL) throw std::runtime_error("Error: please input xQTL summary data file list by the flag --besd-flist.");
        if(geneAnnoName==NULL) throw std::runtime_error("Error: please input gene annotation file by the flag --gene-list.");
        if(ld_min>ld_top) {
            printf("ERROR: --ld-min %f is larger than --ld-top %f.\n",ld_min,ld_top);
            exit(EXIT_FAILURE);
        }
        if(targetsnpproblstName)
        {
            printf("ERROR: --target-snp-probe-list can't be applied for the time being. please disable it.\n");
            exit(EXIT_FAILURE);
        }
        bool targetLstFlg=false;
        unordered_map<string, string> prb_snp;
        vector<int> gene_anno_chr;
        vector<string> gene_anno_genename;
        vector<int> gene_anno_start;
        vector<int> gene_anno_end;
        vector<string> strand;
        read_gene_anno_strand(geneAnnoName,gene_anno_chr, gene_anno_genename,gene_anno_start,gene_anno_end,strand);
        if(strand.size()==0)
        {
            printf("ERROR: please input the gene list file containing strand information.\n");
            exit(EXIT_FAILURE);
        }
        map<string, int> gene_anno_map;
        map<string, int>::iterator iter;
        for(int i=0;i<gene_anno_genename.size();i++) gene_anno_map.insert(pair<string,int>(gene_anno_genename[i], i));

        vector<string> besds;
        EqtlData edata;
        BedData bdata;
        GwasData gdata;
        read_epi_file(&edata, string(eqtlFileName)+".epi");
        extract_prob(&edata, prbname, prbWind);

        // read besd filelist
        read_msg_list(eqtlsmaslstName, besds,"xQTL summary file names");
        if(besds.size()<1) {
            printf("Less than 1 BESD files list in %s.\n",eqtlsmaslstName);
            exit(EXIT_FAILURE);
        }
        printf("%ld xQTL summary file names are included.\n",besds.size());
        int besdNum=besds.size();
        vector<EqtlData> mdata(besdNum);

        long idx=-9;
        for(int i=0;i<edata.include_.size();i++)
            if(edata.epi_prb_id_[edata.include_[i]]== prbname) idx=edata.include_[i];
        if (idx < 0) throw runtime_error("Error: requested plot probe was not found.");
        int prbbp=edata.epi_bp_[idx];
        int curchr=edata.epi_chr_[idx];
        int plotfrombp=(prbbp-prbWind*1000>0)?prbbp-prbWind*1000:0;
        int plottobp=prbbp+prbWind*1000;
        printf("The position of probe %s is %d. the plot region [%d , %d] is set.\n",prbname,prbbp,plotfrombp,plottobp);

        //get gene list in this plot region
        vector<int> gidx;
        for(int i=0;i<gene_anno_genename.size();i++)
            if(gene_anno_chr[i]==curchr && gene_anno_start[i]>=plotfrombp && gene_anno_end[i]<=plottobp) gidx.push_back(i);
         printf("%ld genes are included in the plot region.\n",gidx.size());

        int plotfromkb=ceil(plotfrombp/1000.0);
        int plottokb=ceil(plottobp/1000.0);
        for(int t=0;t<besdNum;t++) {
            read_epi_file(&mdata[t], string(besds[t])+".epi");
            extract_eqtl_prob(&mdata[t], curchr, plotfromkb, plottokb);
        }
        int from_esnpbp=(plotfrombp-cis_itvl*1000>0)?plotfrombp-cis_itvl*1000:0;
        int end_esnpbp=plottobp+cis_itvl*1000;

        printf("\nTo conduct SMR test and HEIDI test, the analysis region [%d , %d] is set.\n",from_esnpbp,end_esnpbp);
        int from_esnpkb=ceil(from_esnpbp/1000.0);
        int end_esnpkb=ceil(end_esnpbp/1000.0);

        read_esi_file(&edata, string(eqtlFileName)+".esi");
        extract_eqtl_snp(&edata, curchr, from_esnpkb, end_esnpkb);
        if(snplst2exclde != NULL) exclude_eqtl_snp(&edata, snplst2exclde);

        for(int t=0;t<besdNum;t++) {
            read_esi_file(&mdata[t], string(besds[t])+".esi");
            extract_eqtl_snp(&mdata[t], curchr, from_esnpkb, end_esnpkb);
            if(snplst2exclde != NULL) exclude_eqtl_snp(&mdata[t], snplst2exclde);
        }
        // read_esi_file(&mdata, string(meqtlFileName)+".esi");
        // extract_eqtl_snp(&mdata, curchr, from_esnpkb, end_esnpkb);
        // if(snplst2exclde != NULL) exclude_eqtl_snp(&mdata, snplst2exclde);

        read_fam_file(&bdata, string(bFileName)+".fam");
        if(indilstName != NULL) keep_indi(&bdata,indilstName);
        if(indilst2remove != NULL) remove_indi(&bdata, indilst2remove);
        read_bim_file(&bdata, string(bFileName)+".bim");
        extract_region_bp(&bdata, curchr, from_esnpkb, end_esnpkb);
        if(snplstName != NULL) extract_snp(&bdata, snplstName);
        if(snplst2exclde != NULL) exclude_snp(&bdata, snplst2exclde);

        read_gwas_data(&gdata, gwasFileName, enableGwasComments);
        vector<int> idx1;
        gdata.snp_bp_.clear();
        gdata.snp_bp_.resize(gdata.snp_name_.size());
        gdata.include_.clear();

        idx1.resize(gdata.snp_name_.size());
        #pragma omp parallel for
        for (int l = 0; l<gdata.snp_name_.size(); l++) {
            auto snp_iter = bdata.snp_name_map_.find(gdata.snp_name_[l]);
            if (snp_iter != bdata.snp_name_map_.end()) idx1[l]=snp_iter->second;
            else {
                idx1[l]=-9;
            }
        }
        for(int i=0;i<gdata.snp_name_.size();i++)
        {
            if(idx1[i]!=-9)
            {
                gdata.include_.push_back(i);
                gdata.snp_bp_[i]=bdata.bp_[idx1[i]];
            }
        }
        printf("%ld SNPs are extracted from SNP BP: %d Kb to SNP BP: %d Kb of GWAS summary dataset.\n\n",gdata.include_.size(),from_esnpkb,end_esnpkb);
        update_gwas(&gdata);

        // eSMR begins
        printf("\nPerforming SMR and HEIDI test for eQTL ...\n");
        EqtlData edata_clone;
        EqtlData mdata_clone;
        BedData bdata_clone;
        GwasData gdata_clone;
        psudoclone(&edata, &edata_clone);
        psudoclone(&gdata, &gdata_clone);
        psudoclone(&bdata, &bdata_clone);

        // one step QC for all data set and keep gwas_clone bdata_clone data unchanged;
        allele_check(&bdata_clone, &gdata_clone, &edata_clone);
        for(int t=0;t<besdNum;t++) {
            if(mdata[t].include_.size() > 0) {
                psudoclone(&mdata[t], &mdata_clone);
                allele_check(&bdata_clone, &gdata_clone, &mdata_clone);
            }
        }
        // Keep the common SNPs, but align BED alleles to eQTL once from the original BIM.
        bdata_clone.ref_a_ = bdata.ref_a_;
        bdata_clone.other_a_ = bdata.other_a_;
        allele_check(&bdata_clone, &gdata_clone, &edata_clone);
        read_bed_file(&bdata_clone, string(bFileName)+".bed");
        if (bdata_clone.mu_.empty()) calcu_mu(&bdata_clone);
        if (maf > 0)
        {
            filter_snp_maf(&bdata_clone, maf);
            update_geIndx(&bdata_clone, &gdata_clone, &edata_clone);
        }

        update_gwas(&gdata_clone);
        read_besd_file(&edata_clone, string(eqtlFileName)+".besd");
        if(edata_clone.rowid_.empty() && edata_clone.bxz_.empty())
        {
            printf("No data included in the analysis.\n");
            exit(EXIT_FAILURE);
        }

        vector<SmrResult> smrrlts;
        smr_heidi_func(smrrlts,  NULL, &bdata_clone,&gdata_clone,&edata_clone,  cis_itvl, false, heidiskipthresh, refSNP,p_hetero,ld_top, m_hetero , p_smr, threshpsmrest,new_het_mtd,opt,ld_min,opt_hetero,sampleoverlap,pmecs,minCor,prb_snp,targetLstFlg, opera_runtime, opera_options);
        vector<int> egstart;
        vector<int> egend;
        for(int i=0;i<smrrlts.size();i++)
        {
            iter = gene_anno_map.find(smrrlts[i].gene_);
            if (iter != gene_anno_map.end())
            {
                egstart.push_back(gene_anno_start[iter->second]);
                egend.push_back(gene_anno_end[iter->second]);
            } else {
                egstart.push_back(-9);
                egend.push_back(-9);
            }
        }

        // mSMR begins
        printf("\nPerforming SMR and HEIDI test for other xQTLs ...\n");
        // BED and GWAS readers compact the input in place. Start each xQTL
        // from the same SNP intersection and the original FAM/BIM row indices.
        GwasData common_gwas;
        psudoclone(&gdata_clone, &common_gwas);

        vector<vector<SmrResult>> msmrrlts;
        vector<int> besdNumNew, incldNum(besdNum,0);
        int missNum = 0; vector<int> missbesdNum(besdNum); // for new exposure num.
        int mprbNum = 0;
        for(int t=0;t<besdNum;t++) {
            if(mdata[t].include_.size() > 0) {
                psudoclone(&mdata[t], &mdata_clone);
                psudoclone(&bdata, &bdata_clone);
                psudoclone(&common_gwas, &gdata_clone);
                allele_check(&bdata_clone, &gdata_clone, &mdata_clone);
                read_bed_file(&bdata_clone, string(bFileName)+".bed");
                if (bdata_clone.mu_.empty()) calcu_mu(&bdata_clone);
                if (maf > 0)
                {
                    filter_snp_maf(&bdata_clone, maf);
                    update_geIndx(&bdata_clone, &gdata_clone, &mdata_clone);
                }
                update_gwas(&gdata_clone);
                read_besd_file(&mdata_clone, string(besds[t])+".besd");
                if(mdata_clone.rowid_.empty() && mdata_clone.bxz_.empty())
                {
                    printf("No data included in the analysis.\n");
                    exit(EXIT_FAILURE);
                }
                vector<SmrResult> msmrrltstmp;
                smr_heidi_func(msmrrltstmp, NULL, &bdata_clone,&gdata_clone,&mdata_clone, cis_itvl, false, heidiskipthresh, refSNP,p_hetero,ld_top, m_hetero , p_smr, threshpsmrest,new_het_mtd, opt,ld_min,opt_hetero,sampleoverlap,pmecs,minCor,prb_snp,targetLstFlg, opera_runtime, opera_options);
                if(msmrrltstmp.size()>0) {
                    msmrrlts.push_back(msmrrltstmp);
                    besdNumNew.push_back(t);
                    incldNum[t] = 1;
                    mprbNum += msmrrltstmp.size();
                } else {
                    missNum += 1;
                }
            } else {
                missNum += 1;
            }
            missbesdNum[t] = missNum;
        }
        vector<vector<int>> mgstart(besdNumNew.size());
        vector<vector<int>> mgend(besdNumNew.size());
        for(int t=0;t<besdNum;t++) {
            if(incldNum[t] == 1) {
                int t_new = t - missbesdNum[t];
                for(int i=0;i<msmrrlts[t_new].size();i++)
                {
                    iter = gene_anno_map.find(msmrrlts[t_new][i].gene_);
                    if (iter != gene_anno_map.end())
                    {
                        mgstart[t_new].push_back(gene_anno_start[iter->second]);
                        mgend[t_new].push_back(gene_anno_end[iter->second]);
                    } else {
                        mgstart[t_new].push_back(-9);
                        mgend[t_new].push_back(-9);
                    }
                }
            }
        }

        // m2eSMR begins
        printf("\nPerforming m2eSMR test the and HEIDI test ...\n");
        psudoclone(&edata, &edata_clone);
        extract_eqtl_single_probe(&edata_clone, prbname);
        read_besd_file(&edata_clone, string(eqtlFileName)+".besd");
        if(edata_clone.rowid_.empty() && edata_clone.bxz_.empty())
        {
            printf("No data included in the analysis.\n");
            exit(EXIT_FAILURE);
        }
        GwasData etrait_gwas;
        get_eTrait(&etrait_gwas, &edata_clone, 0);
        if(etrait_gwas.snp_name_.size()< m_hetero)
        {
            printf("ERROR: %ld  common SNPs (less than parameter m_hetero: %d are included from eTrait %s.\n",etrait_gwas.snp_num_,m_hetero,prbname);
            exit(EXIT_FAILURE);
        }

        vector<vector<SmrResult>> e2msmrrlts;
        vector<int> besdNumNew_e2m, incldNum_e2m(besdNum,0);
        int missNum_e2m = 0; vector<int> missbesdNum_e2m(besdNum); // for new exposure num.
        int m2eprbNum = 0;
        //eqtl ld info
        vector<vector<int>> ldprbid(besdNum);
        vector<vector<string>> ldprb(besdNum);
        vector<vector<int>> ldnperprb(besdNum);
        vector<vector<string>> ldrs(besdNum);
        vector<vector<double>> outld(besdNum);
        for(int t=0;t<besdNum;t++) {
            if(mdata[t].include_.size() > 0) {
                psudoclone(&mdata[t], &mdata_clone);
                psudoclone(&bdata, &bdata_clone);
                psudoclone(&etrait_gwas, &gdata_clone);
                allele_check(&bdata_clone, &gdata_clone, &mdata_clone);
                read_bed_file(&bdata_clone, string(bFileName)+".bed");
                if (bdata_clone.mu_.empty()) calcu_mu(&bdata_clone);
                if (maf > 0)
                {
                    filter_snp_maf(&bdata_clone, maf);
                    update_geIndx(&bdata_clone, &gdata_clone, &mdata_clone);
                }

                update_gwas(&gdata_clone);
                read_besd_file(&mdata_clone, string(besds[t])+".besd");
                if(mdata_clone.rowid_.empty() && mdata_clone.bxz_.empty())
                {
                    printf("No data included in the analysis.\n");
                    exit(EXIT_FAILURE);
                }
                //eqtl ld info
                vector<int> ldprbid_tmp;
                vector<string> ldprb_tmp;
                vector<int> ldnperprb_tmp;
                vector<string> ldrs_tmp;
                vector<double> outld_tmp;
                vector<SmrResult> e2msmrrltstmp;
                smr_heidi_plot(e2msmrrltstmp, ldprbid_tmp, ldprb_tmp,ldnperprb_tmp,ldrs_tmp,outld_tmp,&bdata_clone,&gdata_clone,&mdata_clone,cis_itvl, false, refSNP,p_hetero,ld_top, m_hetero , p_smr, heidiskipthresh,threshphet, ld_min,new_het_mtd,opt_hetero, sampleoverlap, pmecs, minCor, opera_runtime, opera_options);
                if(e2msmrrltstmp.size()>0) {
                    e2msmrrlts.push_back(e2msmrrltstmp);
                    besdNumNew_e2m.push_back(t);
                    incldNum_e2m[t] = 1;
                    m2eprbNum += e2msmrrltstmp.size();
                    ldprbid[t] = ldprbid_tmp;
                    ldprb[t] = ldprb_tmp;
                    ldnperprb[t] = ldnperprb_tmp;
                    ldrs[t] = ldrs_tmp;
                    outld[t] = outld_tmp;
                } else {
                    missNum_e2m += 1;
                }
            } else {
                missNum_e2m += 1;
            }
            missbesdNum_e2m[t] = missNum_e2m;
        }
        vector<vector<int>> e2mgstart(besdNumNew_e2m.size());
        vector<vector<int>> e2mgend(besdNumNew_e2m.size());
        for(int t=0;t<besdNum;t++) {
            if(incldNum_e2m[t] == 1) {
                int t_new = t - missbesdNum_e2m[t];
                for(int i=0;i<e2msmrrlts[t_new].size();i++)
                {
                    iter = gene_anno_map.find(e2msmrrlts[t_new][i].gene_);
                    if (iter != gene_anno_map.end())
                    {
                        e2mgstart[t_new].push_back(gene_anno_start[iter->second]);
                        e2mgend[t_new].push_back(gene_anno_end[iter->second]);
                    } else {
                        e2mgstart[t_new].push_back(-9);
                        e2mgend[t_new].push_back(-9);
                    }
                }
            }
        }

        //SNP info (combined gwas, eQTL and mQTL)
        vector<string> out_rs;
        vector<int> out_chr;
        vector<int> out_bp;
        vector<string> out_a1;
        vector<string> out_a2;
        map<string,int> snp_name_map;
        // All effect columns in the plot share a single allele pair per SNP.
        auto plot_snp = [&](const string& rs, int chr, int bp, const string& a1, const string& a2) {
            auto entry = snp_name_map.emplace(rs, out_rs.size());
            if(entry.second) {
                out_rs.push_back(rs);
                out_chr.push_back(chr);
                out_bp.push_back(bp);
                out_a1.push_back(a1);
                out_a2.push_back(a2);
                return 1;
            }
            int id = entry.first->second;
            return a1 == out_a2[id] && a2 == out_a1[id] ? -1 : 1;
        };

        for(int t=0;t<besdNum;t++) {
            if(incldNum[t] == 1) {
                // rm_unmatched_snp also reverses beta without swapping A1/A2.
                // Keep the QC selection and orient the output once below.
                auto original_beta = gdata.byz_;
                rm_unmatched_snp(&gdata, &mdata[t]);
                gdata.byz_.swap(original_beta);
                update_gwas(&gdata);
            }
        }
        //mQTL info
        printf("\nRetrieving mQTL summary information from plot region...\n");
        vector<string> out_epi_name_m;
        map<string,int> mprb_map;

        long mprbsize=0;
        for(int t=0;t<besdNum;t++) {
            if(incldNum[t] == 1) {
                int t_new = t - missbesdNum[t];
                for(int i=0;i<msmrrlts[t_new].size();i++)
                {
                    if(msmrrlts[t_new][i].p_het_>=threshphet)
                    {
                        mprb_map.insert(pair<string,int>(msmrrlts[t_new][i].probe_id_,i));
                        if(mprbsize<mprb_map.size())
                        {
                            out_epi_name_m.push_back(msmrrlts[t_new][i].probe_id_);
                            mprbsize=mprb_map.size();
                        }
                    }
                }
            }
            if(incldNum_e2m[t] == 1) {
                int t_new = t - missbesdNum_e2m[t];
                for(int i=0;i<e2msmrrlts[t_new].size();i++)
                {
                    if(e2msmrrlts[t_new][i].p_het_>=threshphet)
                    {
                        mprb_map.insert(pair<string,int>(e2msmrrlts[t_new][i].probe_id_,i));
                        if(mprbsize<mprb_map.size())
                        {
                            out_epi_name_m.push_back(e2msmrrlts[t_new][i].probe_id_);
                            mprbsize=mprb_map.size();
                        }
                    }
                }
            }
        }

        printf("%ld xQTL probes are extracted by the estimated SMR test threshold %e and the estimated HEIDI test threshold %f.\n", out_epi_name_m.size(),heidiskipthresh,threshphet);

        for(int t=0;t<besdNum;t++) {
            if(incldNum[t] == 1) {
                vector<int> minclude;
                for(int i=0;i<out_epi_name_m.size();i++)
                {
                    auto probe_iter = mdata[t].probe_name_map_.find(out_epi_name_m[i]);
                    if(probe_iter!=mdata[t].probe_name_map_.end()) {
                        minclude.push_back(probe_iter->second);
                    } else {
                        // printf("ERROR: Please report this bug even I don't this could happen.\n");
                        // exit(EXIT_FAILURE);
                    }
                }
                stable_sort(minclude.begin(), minclude.end());
                mdata[t].include_.swap(minclude);
                extract_eqtl_snp(&mdata[t], curchr, from_esnpkb, end_esnpkb);
                if(mdata[t].include_.empty() || mdata[t].esi_include_.empty()) continue;
                read_besd_file(&mdata[t], string(besds[t])+".besd");
            }
        }
        vector<vector<int>> out_esi_id_m(besdNum);
        vector<vector<int>> out_epi_id_m(besdNum);
        // out_epi_name_m.clear();
        vector<vector<string>> out_epi_name_m_tmp(besdNum);
        vector<vector<float>> out_beta_m(besdNum);
        vector<vector<float>> out_se_m(besdNum);
        vector<vector<double>> out_pval_m(besdNum);
        for(int t=0;t<besdNum;t++) {
            if(incldNum[t] == 1) {
                if(mdata[t].rowid_.empty() && mdata[t].bxz_.empty()) continue;
                if(mdata[t].val_num_==0)
                {
                    for(uint32_t i=0;i<mdata[t].prob_num_;i++)
                    {
                        for(uint32_t j=0;j<mdata[t].snp_num_;j++)
                        {
                            double beta=mdata[t].bxz_[i][j];
                            double se=mdata[t].sexz_[i][j];
                            if(ABS(se+9)<1e-6) continue;
                            double zsxz=beta/se;
                            double pxz=pchisq(zsxz*zsxz, 1);
                            if(pxz<=1)
                            {
                                out_esi_id_m[t].push_back(j);
                                out_epi_id_m[t].push_back(i);
                                out_epi_name_m_tmp[t].push_back(mdata[t].epi_prb_id_[i]);
                                out_beta_m[t].push_back(beta);
                                out_se_m[t].push_back(se);
                                out_pval_m[t].push_back(pxz);
                            }
                        }
                    }
                }
                else
                {
                    if(mdata[t].val_.size()==0)
                    {
                        throw std::runtime_error("Error: No data extracted from the input, please check.\n");
                    }

                    for(uint32_t i=0;i<mdata[t].prob_num_;i++)
                    {
                        uint64_t proid=mdata[t].include_[i];
                        uint64_t pos=mdata[t].cols_[proid<<1];
                        uint64_t pos1=mdata[t].cols_[(proid<<1)+1];
                        uint64_t num=pos1-pos;
                        for(int j=0;j<num;j++)
                        {
                            double beta=mdata[t].val_[pos+j];
                            double se=mdata[t].val_[pos+j+num];
                            double zsxz=beta/se;
                            double pxz=pchisq(zsxz*zsxz, 1);
                            if(pxz<=1)
                            {
                                out_esi_id_m[t].push_back(mdata[t].rowid_[pos+j]);
                                out_epi_id_m[t].push_back(i);
                                out_beta_m[t].push_back(beta);
                                out_se_m[t].push_back(se);
                                out_pval_m[t].push_back(pxz);
                            }
                        }
                    }
                }
            }
        }

        vector<vector<double>> out_esi_ld_m(besdNum);
        vector<vector<string>> out_esi_rs_m(besdNum);
        vector<vector<int>> stend_m(besdNum);
        int out_esi_id_m_Num = 0, ldprbid_Num = 0, mdata_probNum_sum = 0;
        for(int t=0;t<besdNum;t++) {
            if(incldNum[t] == 1) {
                stend_m[t].push_back(0);
                if(out_epi_id_m[t].empty()) continue;
                vector<int> direction(out_epi_id_m[t].size());
                int curprid_m=out_epi_id_m[t][0];
                for(int i=0;i<out_esi_id_m[t].size();i++)
                {
                    if(out_epi_id_m[t][i]!=curprid_m)
                    {
                        stend_m[t].push_back(i);
                        curprid_m=out_epi_id_m[t][i];
                    }
                    int snp = out_esi_id_m[t][i];
                    out_esi_rs_m[t].push_back(mdata[t].esi_rs_[snp]);
                    out_esi_ld_m[t].push_back(-9);
                    direction[i] = plot_snp(mdata[t].esi_rs_[snp], mdata[t].esi_chr_[snp], mdata[t].esi_bp_[snp],
                                            mdata[t].esi_allele1_[snp], mdata[t].esi_allele2_[snp]);
                    out_beta_m[t][i] *= direction[i];
                }
                stend_m[t].push_back((int)out_esi_id_m[t].size());

                for(uint32_t ii=0;ii<ldprb[t].size();ii++)
                {
                    // Sparse BESDs can have empty probes, so probe indices need
                    // not equal the indices of the nonempty blocks written here.
                    size_t block = 0;
                    while(block + 1 < stend_m[t].size() &&
                          mdata[t].epi_prb_id_[out_epi_id_m[t][stend_m[t][block]]] != ldprb[t][ii])
                        ++block;
                    if(block + 1 == stend_m[t].size()) continue;
                    int begin = stend_m[t][block], end = stend_m[t][block+1];
                    int ld_begin = ldnperprb[t][ii], ld_end = ldnperprb[t][ii+1];
                    vector<string> outrs(out_esi_rs_m[t].begin()+begin, out_esi_rs_m[t].begin()+end);
                    vector<string> ldsnp(ldrs[t].begin()+ld_begin, ldrs[t].begin()+ld_end);
                    vector<int> idx;
                    match(ldsnp, outrs, idx);
                    // Signed LD uses the coding of both the lead and the other SNP.
                    // Resolve the lead using the same retained SNPs and ordering as HEIDI.
                    if(idx.empty()) continue;
                    vector<double> z(idx.size(), 0.0);
                    for(size_t j=0; j<idx.size(); ++j) {
                        if(idx[j] < 0) continue;
                        int row = begin+idx[j];
                        z[j] = double(out_beta_m[t][row]) / out_se_m[t][row];
                    }
                    int lead = idx[max_abs_id(z)];
                    int lead_direction = lead < 0 ? 1 : direction[begin+lead];
                    for(size_t j=0; j<idx.size(); ++j) {
                        if(idx[j] < 0) continue;
                        int row = begin+idx[j];
                        out_esi_ld_m[t][row] = lead_direction * direction[row] * outld[t][ld_begin+j];
                    }
                }
                out_esi_id_m_Num += out_esi_id_m[t].size();
                ldprbid_Num += ldprbid[t].size();
                mdata_probNum_sum += stend_m[t].size()-1;
            }
        }

        cout<<"Total "<<out_esi_id_m_Num<<" eQTLs for "<<ldprbid_Num<<" probes are extracted."<<endl;
        //gwas info
        printf("\nRetrieving GWAS summary information from plot region...\n");
        vector<string> gwas_rs;
        vector<float> gwas_be;
        vector<float> gwas_se;
        for(int i=0;i<gdata.snp_num_;i++)
        {
            if(gdata.snp_bp_[i]>=plotfrombp && gdata.snp_bp_[i]<=plottobp){
                gwas_rs.push_back(gdata.snp_name_[i]);
                int direction = plot_snp(gdata.snp_name_[i], curchr, gdata.snp_bp_[i],
                                         gdata.allele_1_[i], gdata.allele_2_[i]);
                gwas_be.push_back(direction * gdata.byz_[i]);
                gwas_se.push_back(gdata.seyz_[i]);
            }
        }
        printf("%ld SNPs are extracted from SNP BP: %d bp to SNP BP %d bp of GWAS summary dataset.\n", gwas_rs.size(),plotfrombp,plottobp);

        //eQTL info
        printf("\nRetrieving eQTL summary information from plot region...\n");
        vector<string> out_epi_name;
        for(int i=0;i<smrrlts.size();i++)
        {
            if(smrrlts[i].p_het_>=threshphet){
                out_epi_name.push_back(smrrlts[i].probe_id_);
            }
        }
        printf("%ld eQTL probes are extracted by the estimated SMR test threshold %e and the estimated HEIDI test threshold %f.\n", out_epi_name.size(),heidiskipthresh,threshphet);
        vector<int> include;
        for(int i=0;i<out_epi_name.size();i++)
        {
            auto probe_iter = edata.probe_name_map_.find(out_epi_name[i]);
            if(probe_iter!=edata.probe_name_map_.end()) {
                include.push_back(probe_iter->second);
            } else {
                printf("ERROR: Please report this bug even I don't this could happen.\n");
                exit(EXIT_FAILURE);
            }
        }
        stable_sort(include.begin(), include.end());
        edata.include_.swap(include);
        extract_eqtl_snp(&edata, curchr, from_esnpkb, end_esnpkb);
        if(!edata.include_.empty() && !edata.esi_include_.empty()) {
            rm_unmatched_snp(&gdata, &edata);
            if(!edata.esi_include_.empty()) read_besd_file(&edata, string(eqtlFileName)+".besd");
        }

        vector<int> out_esi_id;
        vector<int> out_epi_id;
        out_epi_name.clear();
        vector<float> out_beta;
        vector<float> out_se;
        vector<double> out_pval;
        if(!edata.bxz_.empty())
        {
            for(uint32_t i=0;i<edata.prob_num_;i++)
            {
                for(uint32_t j=0;j<edata.snp_num_;j++)
                {
                    double beta=edata.bxz_[i][j];
                    double se=edata.sexz_[i][j];
                    if(ABS(se+9)<1e-6) continue;
                    double zsxz=beta/se;
                    double pxz=pchisq(zsxz*zsxz, 1);
                    if(pxz<=1)
                    {
                        out_esi_id.push_back(j);
                        out_epi_id.push_back(i);
                        out_epi_name.push_back(edata.epi_prb_id_[i]);
                        out_beta.push_back(beta);
                        out_se.push_back(se);
                        out_pval.push_back(pxz);
                    }
                }
            }
        }
        else if(!edata.val_.empty())
        {
            for(uint32_t i=0;i<edata.prob_num_;i++)
            {
                uint64_t proid=edata.include_[i];
                uint64_t pos=edata.cols_[proid<<1];
                uint64_t pos1=edata.cols_[(proid<<1)+1];
                uint64_t num=pos1-pos;
                for(int j=0;j<num;j++)
                {
                    double beta=edata.val_[pos+j];
                    double se=edata.val_[pos+j+num];
                    double zsxz=beta/se;
                    double pxz=pchisq(zsxz*zsxz, 1);
                    if(pxz<=1)
                    {
                        out_esi_id.push_back(edata.rowid_[pos+j]);
                        out_epi_id.push_back(i);
                        out_beta.push_back(beta);
                        out_se.push_back(se);
                        out_pval.push_back(pxz);
                    }
                }
            }
        }

        vector<double> out_esi_ld;
        vector<string> out_esi_rs;
        vector<int> stend;
        int curprid=-1;
        for(int i=0;i<out_esi_id.size();i++)
        {
            if(out_epi_id[i]!=curprid)
            {
                stend.push_back(i);
                curprid=out_epi_id[i];
            }
            out_esi_rs.push_back(edata.esi_rs_[out_esi_id[i]]);
            out_esi_ld.push_back(-9);
            int snp = out_esi_id[i];
            out_beta[i] *= plot_snp(edata.esi_rs_[snp], edata.esi_chr_[snp], edata.esi_bp_[snp],
                                    edata.esi_allele1_[snp], edata.esi_allele2_[snp]);
        }
        stend.push_back((int)out_esi_id.size());


        vector<int> bprank;
        getRank_norep(out_bp, bprank);
        vector<string> tmptmpstr;
        tmptmpstr.resize(out_rs.size());
        for(int i=0;i<out_rs.size();i++) tmptmpstr[bprank[i]]=out_rs[i];
        out_rs.swap(tmptmpstr);
        vector<int> tmptmpint;
        tmptmpint.resize(out_rs.size());
        for(int i=0;i<out_rs.size();i++) tmptmpint[bprank[i]]=out_bp[i];
        out_bp.swap(tmptmpint);
        vector<string> tmptmpchar;
        tmptmpchar.resize(out_rs.size());
        for(int i=0;i<out_rs.size();i++) tmptmpchar[bprank[i]]=out_a1[i];
        out_a1.swap(tmptmpchar);
        tmptmpchar.resize(out_rs.size());
        for(int i=0;i<out_rs.size();i++) tmptmpchar[bprank[i]]=out_a2[i];
        out_a2.swap(tmptmpchar);


        //for plot output
        string plotdir="";
        string plotnm=outFileName;
        for(long j=strlen(outFileName)-1;j>=0;j--)
        {
            if(outFileName[j] == '/' || outFileName[j] == '\\')
            {
                plotdir=string(outFileName).substr(0,j+1);
                plotnm=string(outFileName).substr(j+1,strlen(outFileName));
                break;
            }
        }
        if(plotdir=="") plotdir="./";
        plotdir=string(plotdir)+"plot";
        struct stat st = {0};
        if (stat(plotdir.c_str(), &st) == -1) {
        #if defined _WIN64 || defined _WIN32
                    _mkdir(plotdir.c_str());
        #else
                    mkdir(plotdir.c_str(), 0755);
        #endif
        }
        string plot_path= string(plotdir)+"/"+plotnm+"."+prbname+".txt";
        FILE* plotfile=NULL;
        plotfile = fopen(plot_path.c_str(), "w");
        if (!(plotfile)) {
            printf("Open error %s\n", plot_path.c_str());
            exit(1);
        }
        string outstr="$eprobe "+atos(smrrlts.size())+" "+prbname+'\n';
        if(fputs_checked(outstr.c_str(),plotfile))
        {
            printf("ERROR: in writing file %s .\n", plot_path.c_str());
            exit(EXIT_FAILURE);
        }
        for(int i=0;i<smrrlts.size();i++)
        {
            outstr=smrrlts[i].probe_id_+' '+atos(smrrlts[i].probe_chr_)+' '+atos(smrrlts[i].probe_bp_)+' '+smrrlts[i].gene_+' '+(egstart[i]==-9?"NA":atos(egstart[i]))+' '+(egend[i]==-9?"NA":atos(egend[i]))+' '+smrrlts[i].orien_+' '+(smrrlts[i].p_smr_+9<1e-6?"NA":dtos(smrrlts[i].p_smr_))+' '+(smrrlts[i].p_het_+9<1e-6?"NA":dtos(smrrlts[i].p_het_))+'\n';
            if(fputs_checked(outstr.c_str(),plotfile))
            {
                printf("ERROR: in writing file %s .\n", plot_path.c_str());
                exit(EXIT_FAILURE);
            }
        }
        // output mprobe
        outstr="$mprobe "+atos(mprbNum)+'\n';
        if(fputs_checked(outstr.c_str(),plotfile))
        {
            printf("ERROR: in writing file %s .\n", plot_path.c_str());
            exit(EXIT_FAILURE);
        }
        for(int t=0;t<besdNum;t++) {
            if(incldNum[t] == 1) {
                int t_new = t - missbesdNum[t];
                for(int i=0;i<msmrrlts[t_new].size();i++)
                {
                    outstr=msmrrlts[t_new][i].probe_id_+' '+atos(msmrrlts[t_new][i].probe_chr_)+' '+atos(msmrrlts[t_new][i].probe_bp_)+' '+msmrrlts[t_new][i].gene_+' '+(mgstart[t_new][i]==-9?"NA":atos(mgstart[t_new][i]))+' '+(mgend[t_new][i]==-9?"NA":atos(mgend[t_new][i]))+' '+msmrrlts[t_new][i].orien_+' '+(msmrrlts[t_new][i].p_smr_+9<1e-6?"NA":dtos(msmrrlts[t_new][i].p_smr_))+' '+(msmrrlts[t_new][i].p_het_+9<1e-6?"NA":dtos(msmrrlts[t_new][i].p_het_))+'\n';
                    if(fputs_checked(outstr.c_str(),plotfile))
                    {
                        printf("ERROR: in writing file %s .\n", plot_path.c_str());
                        exit(EXIT_FAILURE);
                    }
                }
            }
        }
        // output m2eprobe
        outstr="$m2eprobe "+atos(m2eprbNum)+'\n';
        if(fputs_checked(outstr.c_str(),plotfile))
        {
            printf("ERROR: in writing file %s .\n", plot_path.c_str());
            exit(EXIT_FAILURE);
        }
        for(int t=0;t<besdNum;t++) {
            if(incldNum_e2m[t] == 1) {
                int t_new = t - missbesdNum_e2m[t];
                for(int i=0;i<e2msmrrlts[t_new].size();i++)
                {
                    outstr=e2msmrrlts[t_new][i].probe_id_+' '+atos(e2msmrrlts[t_new][i].probe_chr_)+' '+atos(e2msmrrlts[t_new][i].probe_bp_)+' '+e2msmrrlts[t_new][i].gene_+' '+(e2mgstart[t_new][i]==-9?"NA":atos(e2mgstart[t_new][i]))+' '+(e2mgend[t_new][i]==-9?"NA":atos(e2mgend[t_new][i]))+' '+e2msmrrlts[t_new][i].orien_+' '+(e2msmrrlts[t_new][i].p_smr_+9<1e-6?"NA":dtos(e2msmrrlts[t_new][i].p_smr_))+' '+(e2msmrrlts[t_new][i].p_het_+9<1e-6?"NA":dtos(e2msmrrlts[t_new][i].p_het_))+'\n';
                    if(fputs_checked(outstr.c_str(),plotfile))
                    {
                        printf("ERROR: in writing file %s .\n", plot_path.c_str());
                        exit(EXIT_FAILURE);
                    }
                }
            }
        }
        // output $SNP
        outstr="$SNP "+atos(out_rs.size())+'\n';
        if(fputs_checked(outstr.c_str(),plotfile))
        {
            printf("ERROR: in writing file %s .\n", plot_path.c_str());
            exit(EXIT_FAILURE);
        }
        for(int i=0;i<out_rs.size();i++)
        {
            outstr=out_rs[i]+' '+atos(out_chr[i])+' '+atos(out_bp[i])+' '+out_a1[i]+' '+out_a2[i]+'\n';
            if(fputs_checked(outstr.c_str(),plotfile))
            {
                printf("ERROR: in writing file %s .\n", plot_path.c_str());
                exit(EXIT_FAILURE);
            }
        }
        outstr="$GWAS "+atos(gwas_rs.size())+'\n';
        if(fputs_checked(outstr.c_str(),plotfile))
        {
            printf("ERROR: in writing file %s .\n", plot_path.c_str());
            exit(EXIT_FAILURE);
        }
        for(int i=0;i<gwas_rs.size();i++)
        {
            outstr=gwas_rs[i]+' '+atos(gwas_be[i])+' '+atos(gwas_se[i])+'\n';
            if(fputs_checked(outstr.c_str(),plotfile))
            {
                printf("ERROR: in writing file %s .\n", plot_path.c_str());
                exit(EXIT_FAILURE);
            }
        }
        outstr="$eQTL "+atos(stend.size()-1)+'\n';
        if(fputs_checked(outstr.c_str(),plotfile))
        {
            printf("ERROR: in writing file %s .\n", plot_path.c_str());
            exit(EXIT_FAILURE);
        }
        for(int i=0;i<stend.size()-1;i++)
        {
            outstr=edata.epi_prb_id_[out_epi_id[stend[i]]] +" "+atos(stend[i+1]-stend[i])+'\n';
            if(fputs_checked(outstr.c_str(),plotfile))
            {
                printf("ERROR: in writing file %s .\n", plot_path.c_str());
                exit(EXIT_FAILURE);
            }
            for(int j=stend[i];j<stend[i+1];j++)
            {
                outstr=out_esi_rs[j]+' '+atos(out_beta[j])+' '+atos(out_se[j])+' '+(out_esi_ld[j]+9<1e-6?"NA":atos(out_esi_ld[j]))+'\n';
                if(fputs_checked(outstr.c_str(),plotfile))
                {
                    printf("ERROR: in writing file %s .\n", plot_path.c_str());
                    exit(EXIT_FAILURE);
                }
            }
        }
        // output mQTL
        outstr="$mQTL "+atos(mdata_probNum_sum)+'\n';
        if(fputs_checked(outstr.c_str(),plotfile))
        {
            printf("ERROR: in writing file %s .\n", plot_path.c_str());
            exit(EXIT_FAILURE);
        }
        for(int t=0;t<besdNum;t++) {
            if(incldNum[t] == 1) {
                for(int i=0;i<stend_m[t].size()-1;i++)
                {
                    outstr=mdata[t].epi_prb_id_[out_epi_id_m[t][stend_m[t][i]]] +" "+atos(stend_m[t][i+1]-stend_m[t][i])+'\n';
                    if(fputs_checked(outstr.c_str(),plotfile))
                    {
                        printf("ERROR: in writing file %s .\n", plot_path.c_str());
                        exit(EXIT_FAILURE);
                    }
                    for(int j=stend_m[t][i];j<stend_m[t][i+1];j++)
                    {
                        outstr=out_esi_rs_m[t][j]+' '+atos(out_beta_m[t][j])+' '+atos(out_se_m[t][j])+' '+(out_esi_ld_m[t][j]+9<1e-6?"NA":atos(out_esi_ld_m[t][j]))+'\n';
                        if(fputs_checked(outstr.c_str(),plotfile))
                        {
                            printf("ERROR: in writing file %s .\n", plot_path.c_str());
                            exit(EXIT_FAILURE);
                        }
                    }
                }
            }
        }
        // output gene annotation
        outstr="$Gene "+atos(gidx.size())+'\n';
        if(fputs_checked(outstr.c_str(),plotfile))
        {
            printf("ERROR: in writing file %s .\n", plot_path.c_str());
            exit(EXIT_FAILURE);
        }
        for(int i=0;i<gidx.size();i++)
        {
            outstr=atos(gene_anno_chr[gidx[i]])+' '+atos(gene_anno_start[gidx[i]])+' '+atos(gene_anno_end[gidx[i]])+' '+gene_anno_genename[gidx[i]]+' '+strand[gidx[i]]+'\n';
            if(fputs_checked(outstr.c_str(),plotfile))
            {
                printf("ERROR: in writing file %s .\n", plot_path.c_str());
                exit(EXIT_FAILURE);
            }
        }

        fclose(plotfile);

        cout<<"Information for plot has been saved in "<<plot_path<<"."<<endl;
    }


}  // namespace smr
