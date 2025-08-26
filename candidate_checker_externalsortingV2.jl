

import Pkg
using Pkg
Pkg.activate("test_env")
Pkg.add(PackageSpec(name="NautyGraphs", version="0.4.0"))
Pkg.add(["GraphIO", "Graphs", "SQLite", "DataFrames", "DBInterface", "Combinatorics", "TimerOutputs", "BenchmarkTools", "Glob","Plots", "ThreadsX", "JET"])

using Logging
using SparseArrays, LinearAlgebra
using NautyGraphs
using Graphs
using TimerOutputs, BenchmarkTools, Glob
using GraphIO.Graph6
using Combinatorics
using Base.Threads
using SQLite
using Serialization
using ThreadsX

const NUM_THREADS = Threads.nthreads()
const HASH_THRESHOLD::UInt64 = 8_000_000  # you can flush when total hashes reach this threshold
const BATCH_SIZE = HASH_THRESHOLD
const Add::UInt64 = 1

function flush_accumulated_hashes!(hashes::Vector{UInt64}, idx::Int)
    sort!(hashes)
    local counter = get_next_batch_counter(idx)  # This call now happens under the lock.
    local filename = "experiments/candidate_checkpoints/hash_batches_$(idx)_batch_$(counter).txt"
    mkpath(dirname(filename))
    open(filename, "w") do io
        @inbounds for h in hashes
            println(io, h)
        end
    end
    @info "Flushed accumulated hashes for idx $idx with $(length(hashes)) hashes"
    empty!(hashes)  # Clear contents but preserve allocated capacity.
end

# Helper function to get the next batch number for a given idx.
function get_next_batch_counter(idx::Int)
    pattern = "experiments/candidate_checkpoints/hash_batches_$(idx)_batch_*.txt"
    files = Glob.glob(pattern)
    max_counter = 0
    re = Regex("hash_batches_$(idx)_batch_(\\d+)\\.txt")  # use interpolation in a normal string
    @inbounds for file in files
        m = match(re, basename(file))
        if m !== nothing
            counter = parse(Int, m.captures[1])
            max_counter = max(max_counter, counter)
        end
    end
    return max_counter + 1
end


@inline function process_combination(comb, g, n_g)
    atomic_add!(n_g, Add)
    if n_g[] % 100_000_000 == 0
        @info "Processed $(n_g[]) combinations"
    end
    subg, _ = Graphs.induced_subgraph(g, comb)
    groupsize::Int64, _, _, canon_hash_sub::UInt64 = NautyGraphs._nautyhash(subg)
    if groupsize > 1
        @info "Symmetric induced subgraph: $(groupsize), $(comb)"
        return 1  # Indicate candidate found.
    else
        return canon_hash_sub
    end
end
    
    
############## Modified asymmetric_depth_checkpoint ##############
function asymmetric_depth_checkpoint(g::NautyGraph, heuristics::Bool, verbose::Bool=false,
    max_depth::Int=typemax(Int), start_depth::Int=1,
    checkpoint_file::String="checkpoint.jls", result_file::String="final_result.jls", idx::Int=1)

    accumulated_hashes = Vector{UInt64}()
    sizehint!(accumulated_hashes, HASH_THRESHOLD * NUM_THREADS + HASH_THRESHOLD)

    n = g.n_vertices
    n_g = Base.Threads.Atomic{UInt64}(0)
    n_g[] = 0

    grpsize::Int64, _, _ = NautyGraphs.nauty(g, false)
    if grpsize > 1
        serialize(result_file, 0)
        return 0
    end

    candidate_found = false
    @inbounds for current_depth in start_depth:max_depth
        if verbose
            @info "Outer loop current_depth: $current_depth"
        end
        # Process combinations in batches.
        for batch in Iterators.partition(combinations(1:n, n - current_depth), BATCH_SIZE * NUM_THREADS)
            resize!(accumulated_hashes, length(batch))

            # Materialize the batch into a vector.
            ThreadsX.map!(accumulated_hashes, batch) do comb
            # batch_results = ThreadsX.map(batch) do comb
                process_combination(comb, g, n_g)
            end
            
            # batch_vec = collect(batch)
            # Use static scheduling via Threads.@threads over indices in the batch.
            # batch_results = Vector{UInt64}(undef, length(batch_vec))
            # Threads.@threads for j in 1:length(batch_vec)
            #     comb = batch_vec[j]
            #     tid = Threads.threadid()
            #     atomic_add!(n_g, 1)
            #     if atomic_load(n_g) % 100_000_000 == 0
            #         @info "Processed $(atomic_load(n_g)) combinations"
            #     end
            #     subg, _ = Graphs.induced_subgraph(g, comb)
            #     groupsize::Int64, _, _, canon_hash_sub::UInt64 = NautyGraphs._nautyhash(subg)
            #     # Check membership in this thread's portion.
            #     if groupsize > 1
            #         batch_results[j] = 1
            #     else
            #         push_local_global!(global_hashes, local_counts, tid, canon_hash_sub, NUM_THREADS)
            #         batch_results[j] = canon_hash_sub
            #     end
            # end

            # Process batch results.
            @inbounds for res in accumulated_hashes
                if res == 1  # Candidate found.
                    candidate_found = true
                    @info "Candidate found"
                end
            end

            flush_accumulated_hashes!(accumulated_hashes, idx)

            if candidate_found
                break
            end

            # Check if the total number of accumulated hashes exceeds the threshold.
            # if total_hashes >= HASH_THRESHOLD
            #     flush_global_hashes!(global_hashes, local_counts, idx, NUM_THREADS)
            # end
            empty!(accumulated_hashes)  # Clear contents but preserve allocated capacity. 

        end

        if candidate_found || current_depth == max_depth
            serialize(result_file, current_depth)
            return candidate_found ? current_depth : max_depth
        end
    end
    return max_depth + 1  # No candidate was found.
end


# d~~fNB`vDeR_dpcVPUSTNaZYE{kJubTIpXMcTbUAdTViMYkRXBkQs[mgy\\IqHwnwMMKckspk\\@hNFTXfKgmWmHVfEJTaqTPYTphxcZkkNYEebri[
    # d~~fNB`vDeR_dpcVPUSTNaZYE{kJubTIpXMcTbUAdTViMYkRXBkQs[mgy\\IqHwnwMMKckspk\\@hNFTXfKgmWmHVfEJTaqTPYTphxcZkkNYEebri[
g6_lines = """
d~~vVBPpTPsgeXcsqR{X[ab]FsKLqjKMT`\\XUJByl@xIfLIRTMBQuhMHUY\\QFLemMdHcksYrhXfAxWxbZDtOnHQFRI]bPj`L\\IZBbgXzWmFDtLYi   
d~~fNB`vDeRge`cmPc{Rs`juDYsFjJTDLUIsTKFyeMViLpiRTRBQw{HhFNLQMxDJMQXmosrgTXhZJL@bkdPkmcYrJJRMUN@Ss]LzCyYhWyEfStSl
d~~vFF_qlTRWdhdQqM[YhaNYEX[J[jJBX[KNUKtAeHziTSvRSqkQZStGzMCyLkUUNCLpSslWXpeqKsxbhTL[mIwM{IprTqXRTfsDCuqmCjEfwW]b
d~~vFF_rLTRgdaclqKsU`aZuFYsHzbJ@tYHVUSmAkEviM[kQlXKQjiRgzoQiJW\\tMIklKucsJXeZFd@bqWwklFLeWJEhuoxUicZZcuZITsFFFXXp
d~~vFF_rLTRgdacjqKsU`a\\uFYsHzbJBdYPUUQmQkEviM[kQliBQjX[gzoQqJW\\rMRHjcsqkpPfIpHhdpct[mErbeJIfRehQuVhXCyhhXhFFTTWt
d~~vFF_rLTRWeQeHqpSMf`^aDtsDzRFBdXSfTOyqdtGiUYTRbSdRIZ[hMrJQM[X]LUEl_slTIxhLVHhfIWyOmSeYbJcuPSxRThNVDJW~BeEfMYZS
d~~vFF_qlRRPdKdJqKsYhaqyFTsLsrJL`[OyUWZIe}@IUgyR`uQRQbtgtcvYBrr[Mcj@suKjcxiQlYpfDctSkxSQ|IhU|_pP|JRScyXn?fEVcvPX
d~~fNB`vDeR_dpdJPU[RwaXyEx[E|bTHTYLWTSrQdKniNTCRXdBQqR{gykSyHrfwMKXawsnBFXfF`pPaw]xOmIkmXJSekVhYZadfCubkcyEelTpb
d~~fNB`vDeRgeHcmpXcRb`leEncItrTDT[IUTH\\Ye[TIMczQw{IQeN]GyW{qJyOuLc[f_sijqXeMqrPboxJKmc[mHJTh?~pYYf`dDFWxjFEfYPlY
d~~vFF_qlTRWdhdSqL[YXaNYEX[JkjJAx[GuUHrYeqLiLd\\RcmWQ[kegylCqL[ijNDB`[sxoHxeHyuXddNKSlJJNGIqxK]XRif`IctpVStEfsRdY
d~~vFF_qlRRPdLdIqKkYXasyFUsLqrJLP]DEUQuAdl_iNCvRS]YRGN|GriZQF]JbMcZC[uKjLhicmhPfBdSskySJ\\Ihe}OpPzJLScxXfofEVaxdw
d~~fNB`vDeR_dMcxpicTTa\\UEk{E~BTG\\XItTRRIdbMiKu\\Rhs@QsUkgzFBqH{NeMJ[EkvDcf@hcwyHcwuJ{mBrxIJRatghRpKU{cm\\KFkEerYhF
d~~fNB`vDeR_epdMPS{Rw`juDrcExjTHLUKqTPrYd_~iMpPRX[HQqqthFNMIMtHLMIjJKslFfHfF`s@azEhcmPiNJJSdkZhYWysrCurGeyEetQtb
d~~vFF_qlRR_ehdVQMsXS`tMFJ[DzbLGtXO{TosahPliTplRFPxQphuhNhBiJfbcMQM{osplHheZFW`deLkWmYcJUJdEmGxRMjBmcltAvMEeuTNg
d~~vFF_rLTRWeSeHqpSMV`^aDtsDzRFFDWhqTcXqekdILTfRRJXRPU{hVabiLerSLUEmOslTIxhLUZHfIXgomSeiRJauD[xRdjBVDJWzpeEfiSnQ
d~~vVBPodPsje\\dkQFk[PaS}FhSMKzIhpawiV?miqoyIYKzRJH|QxQiguyIIJshpLPZMSshZh`fDfGhc{LxWmRLaYIr[D]`RUYlJbbwPyuEhlQyw
d~~vFFarDQRReWeIqhKMf`nQEusB|RHqdWqeToiaeipIJkjRbH{Qi]MhMqYiJUZ[LXIiKsYZx@dXjJXdMM{GlMSJ|JKZDYXUsXgkdYM\\PJF`uSmb
d~~vFFaqTPRodMclqLKWzauaFS{J\\RHol[IkUcYybdjIJkYRXHhQncBgxZCyLIvpMW]AkuG|ThikSYxe]JX?lRRQhIrKmSxPyZKuCu[eWvEhburW
d~~vFFaqTPrSdcdFQK{YrapmEjKJ{JHfP[asVBBac}QiMKyQtXLQiVZGxUVYJgvoMQitWvDQL`euHSpbPxwkmQ\\UDJPRwv`P|FTJctmIVSElchVh
d~~vVB`pTErKeFckqTkXebJMF]CMBzHStXQqTeYAkK^iekgQwRjQtStHFTmqF\\bqMaLxWtJbePbqpsPbMMrSmbSQtJTIkXXS}Q]KcuedbVFRFDvg
d~~vFF_qlRRoePeKqrCKv`\\YDmkF]bJCtWhfTKkqekjIXNDRVAdRQtDhStmiLiLULoXkSslXLPd\\ClhbeW{SmDZehJElYcxUfQB{dVabLkEVI}bB
d~~vFF_rLTRWeHdaQh[Rx`suDvKD~BFETXTFUO}QdsWiUMVRbaeRIxWgxedyJheeLUIicslTWphKvLXfLGYomTEUTJcmPWxRQxmVDJS~DeEfUYVS
d~~vVB`pTHRHeLdaQYkS}a]YFfKLtbDu`[[ISsVYdNJILsYRT[PRKfAhTLTyMWlyMQuD[uQeThjBcUp`xrqKmKlFTIxDkhpUdVOtCjwlTbFGr|_m
d~~vFF_rLTRIdgcrQL[WzasmEvCJ[ZJBhYHNUJgidepIMd\\RON{QhtUgzgQiMt_tNOqawuKUmPkLqjHbjGswjULoRImJ@zpR[eYxCfJ^D[FExXMM
d~~vFF_rLTRHdgctQM[WzaqmEvCJ[ZJGxYPMUJgidUrIMd\\RON{QhtUgzgQiMt_tMph@suHlq`iMfo`hRc^WmQYdjI]PiepRfQbLcVembsFFbRNE
d~~vFF_qlRRaeoeJQqSM]`hyDxkB|bJBTXBfTRBidxCiTZFRKdkRImRhYjIYMijWLa[ugteSJPdbhLXbkUhKmYKUXJFKxSxUXXrKdSx\\RdEUxQ^W
d~~fNB`vDeRCdocVpdkUwaYmEvcLkrTJDULoTIiyeMVIN_rRSyQRSNNH[qcqDqzdNBbDkyakh`hgtSxbeiaklFRphIeRrVHMXi]UCnKSsuEekthR
d~~fNB`vDeRgeJcipo{Rb`kuD[kFwjT@xULRTKkieTYiMkhRQ\\MQxaehFW{qMmPJMPVWssxKVHhK^pPebcwsmdaFfJUeAkxStMbyCluMabEfEzPL
d~~vFFaqTPrWeKdUQc{Y\\`sqEl[D|RHdL[SNUaqalCwiLMVQfLUQXZ\\gy]IQJwdXLbIkkrTbM@b]Ibpasz[[mHVscJPeuThXrOUwd[VClLElpILj
d~~vFF_qlRRaeoeJQpSMm`hyDxkB|bJAtWqjTKhqeiKiXlJRRHiROvYhT]AyLwpLLa[ycteSQpdbhRXb[TYkmYKXXJFKtWxUhZKKdSxZTdEUt\\FI
d~~vVB`pTErceScmqK[Y\\afME|CLLZHPtWplTa[yekTiLoxRcqpQwNHhFyIqMhgrMahd[stgBxgszYXeZQ[glQfaXIhtYKxRwTpXC{YRWrFRTLoZ
d~~vVBPpLQShe`dUqU{Tsa]UFE[LxJDwdaZhVEDarHYI[PuRDr]QVgnG{yGqMRhrLJMLKsU\\lHebiohbUNkCnPIDeJgJieXRl_fVbdYXMmEbYvig
d~~vFF_qlRRWeKdaqecY]`uiDfkDzbJ@l[HNU`iybrDILwbRTLBQktWgyZJaLWtmLeY@ssuRCxfKXQheFeuSmTEieJImEkxTZIjPdJP}pkEVMYZa
d~~vVB`pTHRIeJdcQT[S}a]YFfKMxbDx`[YISpxYdazIMsPRRFSRK{PhXLUyLSl{MoMbctJSNhgzQkpbYfpGmdEDrIfbZHhRepavCyS}HbFHJyqX
d~~fNB`vDeRWeJdKpg{To`i}DtSExjX@\\ULbStRAbUNIFR]RSkbQxUMhSumaMtOtM_]uoueSIxiRhlXbhUgwlMLVAIepuMHRr`BecuwSwnFFFYTY
d~~vVB`pTErJePckqT[XdbIuFcsKyZHddYPfToqahXUiTebQfeZQ]YIHKp}iMegmNAFh[s^`DxbqpkPbMNSsmdKJTIqkuUPTiehLcxTmSsFTLMOn
d~~vFFaqTPrWdcdFQK{XrahmFJKJ{JHfP\\AsVBBac}QiMKyQsVJQjX\\GtUVYJgvoMIbz_u`[UPet_xHbZDTwmVBBdJPMtihQtZanCxilJQElchVh
d~~vFFaqTPrSeSdPqfKX]`tMEikE}JHeL[SNUahamCwiLMVQfUUQXZ\\gu]IQJwdXLFIucrXge`dKvhXb]IUwnDaPwJaTz`HYSxbnDMVHhUElhIL\\
d~~vVB`pTKrKeSdJQS[TvaNiFVCMXZDdX[IiU`RqhbeiJq^Qs\\KQ^QIg{eSqLUZbLLJWgrWiZHe^AJhbUhkwlaYWtJOxyohWyqlTdTa|hIFddA^h
d~~vVBPqTIsSfBdDQVsVYa[qFF[LrRCzP`mLU_ryhjJI[MURTsBRMDmGyTgqL[efMLUO[v_MGxiRijPa}DkwmHZmCJHihyhUhKuMbRUdlkEYmUdi
d~~fNB`vDbRPePdgpg{Tw`vYCysFejUDLTXaSjpIdJfIMdjRpckRIrShRFnIJko]MKqa[uRTSPkW]]PiThT{kseuIJJ[YTHVBolZCZp]FeEUUxpe
d~~vFF_qlRRaeWciqS{Wz`taFLkJsrJHh]BETSuAebeiLtIRGjyQrKjhFJmqLyHiMRREwuHZk`hpKspdhTJ[mIwVUIsl[GxTmQSxCky]JJEV`zDe
d~~vVB`pdIRHeLdUQTKXtaxMEvcE}RBtDYJbUTSahH^iFuIRJRJQsZTg{QvAMwpLLaMfWtULHXfJGh`deTK{mMFFiJKUu_xSxjokdLYe\\hFO}W\\k
d~~vVB`pTErceQcmqK[YlafME|CLLZHTTWplTc[ie[ViMopRcqpQwNHhFyIqMXirMFJXKuBtFXipSmPdYozKkiVpbIxWcm`UclwXcmjLOjFRpIsl
d~~vVB`pTEr`eFc]qKk\\BaxIEu[KtrHdLYPrToqahhSiTYbQfYZQ\\dJHLp]IMXilMIkrKslLe`exHQpeD^iKlWYNLJP{SsXTeYsSctiVKrFSVKNi
d~~vVBPqDIsfeMdUQQ{\\KaxIFB{FqrKg\\bicUSTqhdUI[mAR[RIQVi\\GtY\\iKxh{MaYmKtAvx@djFKHb[YwolDwNkIucbdxPmjdVBpXg{YFJEkv`
d~~vFFaqTQrOeLdWqfSTX`tqE\\[JZbHgl]CYTQ\\IdjIiJo}RTIqQwtDhFZNALTTNNAVO{rNBKxdpXWpbLqmSmMcZSJKpxOhRYTtFcyVMCmEs[ird
d~~vVB`pTKrIeIcpqT[Xua\\iFdSKxZDbT[DZTSxQez?ITotRQimQwLlhFqjqLerWMLKqWtaMMXhXZh@aufiWmFFQ{IvaDSxUQzTMClmDZUFcNEVe
d~~vVBPpdRSgeEctqS{W}anIFsKJTjG{T`v`UXdAidUiUIyRgMiQqpxhFfMaMZ_vN@LhwuhbCpc\\Yypbqp[SjQewkIpUv`XLshcnBjH`NkFHr[pF
d~~vVB`pTDrKeFcuQS{ZCbE}FTSLXjIdTXLJT_lyhhWIXYfRg]BQmEmHFo|qFnAeMcXqWslKxPhUeLxbt_yOm]CQtIpfRV`RBzdZCxd\\oMFTSgux
d~~fNB`vDeRcdXcjPYSTjaUUFMkHvRT@\\XLcTSfAeFriTqZR`R|Q]ahgvIeIJjFPNAquKuRaj@biYch`pnhKlKquXJHfYZPVF_f\\Czb@iuEfhP]b
d~~vVBPqLIsheHdeQVSVMafqFBsJhZFaLbIkUPbykJdiaxiRUhHRMEmGtuHyFip[MTKbcu_mdXbUrJX`~Bo_meJAtJCtyqxSxijYBlIaYlEqYuih
d~~vVBPpTQSueEcmqS{WxayMFRKJ[jGv`alFUKeykS\\ikFhQ{ScQdlJhLs[iMrQTNOh_{r@vuHb}?]@axpq{kh\\fIItbTH`LLUstbpiPuqFLRKM\\
d~~vVBPpdPsjeQdIqQsVAaNmFdsMfbIDt`lbUSxIlDYIejGREU}QxajHVEmaE}G}MPNTcrwQIXdbTiXc^bXgmJFDyJ`VMopJsYpLbiqQkjFJHizH
d~~vVB`pdIrCeFdWqYkU\\a]qEtcLWzBl`[KiTT`qeRhIVQRRLFYQkYxHLwfiMEvsM_ruSslRNHfHTg``tZ[SmbSErJQL{YXUwWt[Cr{KMtFS]Dpm
d~~vVB`pTErJePckqT[XebImFckKyjHStWsqTeYAkK^ii[gQwRjQlTTHJT]qF\\bqMaLxWslbePbqpsPbMMrSnBQQtJLJKXXS}Q]KcyUdbVFRFDvg
d~~vFF_rLTRWeJdaQg[Rh`uuEtsB~BFBdYBxUTPqdphIMXVRRKiRIxSgxpbyLkVELUIecslRM`hKz`xfLGYomTEeTJSmPXXStNpTdLJex[EfUUVS
d~~vFFaqTPRodUcrqLKWzamaEs{JlRHqh[IkUcYybdjIFkYRXHhQvcBgwj^ALUpNMLEbKuaqXXieYKpeXXZSlGzRfIs\\Kf`R]FTOcro}gjEhrUpi
d~~vVB`pTErKeFckqTkXebJMF]CMBzHStXRITeMIkLMiekgQwLlQtSrHFTlqF]RqMaRxWtJbePbr_rPbKnsSmbSIuJTIiXhS|amIcuhebNFRFDvg
d~~vVBPrDISNeJdKqXkVBaeeFU[LrRKUhbTgUUIadhiiTT\\RYeHQ\\`tGw[}YHyrsM@}[[ucMdXj?{tXauZwCk[rNIIySsTPTmDTFbpsbUbFS\\Hp\\
d~~vVB`pTErJePckqT[XebImFckKyjHStWtITeMIkLMii[gQwLlQlTRHJT\\qF]RqMaRxWslbePbr_rPbKnsSnBQIuJLJIXhS|amIcyXebNFRFDvg
d~~fNB`vDbRgdEcjPc{UsapmExkFmbTDTY`[TbqYeFfIMdhRTPiQMwsgzEbiJ[pmMQjIwuMFMXhf`W`eiSjSmcq`~JR[Ug`SqyMmcmP}PYEND|HL
d~~vVB`pdBr`eRdGqYcSza[yFbsLyRIbpWrTSuoieLUiTMbRXFBRRSthFtKiLkLTMgY`[skfk`guq[pbx`csmYKUeIqdyV`TIvsJCw{iNLFSJkr[
d~~vFF_rLTRPeWePqqKM{`liDjkBzbJITXSeTJDidVEISvNRQb}QsuDhVKbIMijPLQ\\TWsrQXPfKX`hepTU[mIsmSJ`YsxhRdfHTdFhkjkFFeQmq
d~~vFF_qlRRaeaeXQpSMm`hyDxkB|bJCtWqjTKXqekKiT]BRRHiROvZhXlIqLwpLLo[kcsmTMPehZPHbYTYsmYKXXJFKtWxTbhM[dSxZTdEUt[Ng
d~~vFF_rLTRQeWeQqokM{`liDjkBzbJBTWkeTRDydfCITVNRSbmQtXUHWzKqLqhRLokicuLKYpbkgyHbiV@{ket`yJE[rhhUpXMUdTpZXcFEuTUR
d~~vVBPpLQsqeUeJQ[KTd`xeE\\sI^REPx`tbU@tyilIifBYRobkRc[hhThZaFuGVLiH`ksb\\qXeLcypc}RIkldWHuJEkyZHRwhkTBhLhwLEliIiV
d~~vFF_qlRRoe`dUQLSWv`jqDtkFlbJCtWikToYihhiILw\\RPL{QstNHVdBQKurLMSxOkuWqwPdiLKxdFqrSkqNpKJJSdwxUWzUMCxs`neEVQvJI
d~~vFF_qlRRWeIdQqec[m`uiEfkBzbJDL[PMUPiydrDITwbRbLRQ[tWgyZJaJWtmLaeyctdoHpeiNIPddoi{k{KcuJE[tgxURXuIdSq~DdEViQzg
d~~vFFarDQrSeQdRQc[Rj`myEuSE|JBbdYBtULaqjDKiZETRFPyQjiHgyXmIJYo}LdIpouLEspb]IVP`szg{nA[iXJPks^HXpgZKdTL^OdEtUFIj
d~~vFF_rLTRWecdQqckRn`qyD{KD|JFFDXAnUJJYiqLITYTRdIhQZUFgyiiqLdqqLhb@suKq[pbjEUPbcxh[lEVh[JI\\XiHWuUfNDZFDQyEfpUMd
d~~vFF_rLTRSeQc\\QK{Wv`uYFUKL[jJDhYDVUQjImMCIVDURdMEQ[qzGleZqDujsLa]ZCtPUs`hUSuhdlIKkkcnrIIskbrXUYrFMDNgbFeFFbRYR
d~~vFF_qlRRoePeKqrCKv`\\iDlkF]bJCtXItTUSadXLiS^LRKXwRJafhYhjaMkheLoYdoslTSpdlEShbeXosmDVihJEmUWxUVGN{dVbCjkEVI{j`
d~~fNB`vDqQwclciPk{TeajUD]SIrZLAlWejTLRIeUgiM[XRpMBQrX]HRP{yJotsN?\\}_uMJkPeiSlPb[jDskik]kIskiV`RgyiLcv[AM]FF[PtR
d~~vVB`pTDR`eWeFQM{Uu`vIErKL[jHrDYQNToVAhwciT[bQfiZQ\\PjHLjMIMLelLEtXKrSqhXeRViHb[XtWmckD{JUeBqhYMMeedUMjOlFGm}Gl
d~~vFFarDQRKeTdJQUSXr`uMFNKD~BHsLYXITpKahFYIJh^QsxIQid}HLfJqJiheMa\\FotIixPdhZGpbVbDkmdIicJFHsnhRkoY|CyYYpLF`f[Wx
d~~vVBPqLISZeFd`qk[[pa\\UFg[DvJGyTb`jUQbqlgKiXYeRIm[Qs[tGqulqJ}?]MM`xGsp\\DXdXeuHalpxKmBMyTJUKiUXVLGF|BgljLBEjUJed
d~~vVB`pTDR`eFc[qLk]BammFUSLyJHtHYPrTgqaixOiXYbQfWzQ\\akHLqliLHymMKrPcslQdxehXQxeTNiClWYNLJP{SsXVIKtScrZNCrFGN}IY
d~~vFF_qlTRgeSdbQ[sWu`iyDs{B}bJCtWhiTckihbjILwXRbFTQsrJhLeeqMiV`MOvW[syKSxePnsPdiKm[l[EhUJHi{oXTjaPqcx]BkfEfiRdi
d~~vVB`pdIrIeId`qVSY[ah]Dr[FzBDUpX_mTXMAgrZiYwkRLocQkduhJuLqMQvkMQpisssVd@eJerX`|QkwmO{a~JJQyh@UwWyQc{[asVFaklTF
d~~vVB`pTDR`eFc[qLk\\BaumF\\CLkjHtDYPtTorAhxOiTYRQfXZQ\\cjHLpmIMHulMXP`ksZXcxehTQxeTNiClW[NLJP{SsXTeUsSctifKrFGN}IY
d~~vVB`pTEr`eFc^QK[\\BaxIEu[KtrHdLYPrToiahiSiTUbQfYZQ\\dJHLp]IMYilMIsrKskle`eo\\YXeNJaclYoVCJPMquxTeYsRCtiVKlFSVKNi
d~~vFFarDQRSeRdcqM[Xp`vEEnSBzRHpLYXIURKqhMUiMUcQwTnQNbZGyrBaMVJbLXIhStH[^HdTrX@cyNhKlUFEhJIsimhUfQULDUmANjF`N[ei
d~~vVBPpTPSNeldcQhKYpafUEfkFVbHqLbCnUPZIpQvi]FCRFg{QelTg{QrILyO\\Laihksk\\ThcmfYHa~?rsnDQQuJSfYIPVRIIbbcudqVE[qtbM
d~~vVB`pTKrCeFdWqYkUla]qElcLWzDlH[KiTT`qeRhIVQRRLFYQkYxHLwfiMEvsMWFf_sbrdXd]Q[`axVqSnDQPrJEtQzXUTZ`wCneCstFcZDqj
d~~vFF_rLTRHdXdIqYc[bajeFRkBzbJ@tXHfUHZYkg[iSZ\\QupHQlkDgxjJQJ{DRMTSbguMbN@fF_bpdpXWsmHUxUJPfXUXRc]s\\Cfki\\iFEmWlq
d~~vVBOp\\PSpeTdJQ]KYqaiyFE{F{bIuPbgNURhAhWliUwURWVLQmLUHQzHiMJUtMWeakuO{kheReixbNJROmsaBXIV[LhXH{Ym\\BoY{w[FEi}DL
d~~vVB`pTDrKeFcwqR[YpbHmFTSLYZHdXWjTT`JyieSIXefRf_bQmEmHKN\\qFnAeMcXqWtJQxPhXeLxbxOyOn@wQtIpfRV`Q{NdZCtXloMFLTGux
d~~vVB`pdIrCeFdWq[cY\\amYEvcEyrBkdXKiTdKqhiVIFTmRIuLQwTdhZodIMFjTMSpxOuGulXeVQh`d]CvKmDNqYJJFRXhTdqSyCnceTLFS]EYf
d~~vVBPqTGs[eJdgqrcXpaVqFD{FubH[dbXFUDfYhqXi\\DPRoddQk]PGp|MyJlIUMQjXSt@^VHc|C{hbj`bKmTJHUJZEBgXTUhUubi[SVMEhL~AL
d~~vVB`pTDR`eWeFQM{Uu`vIEuSLUZHrDYQNToUahwgiT[RQfiZQ\\PjHLjMIMLilLEtXKrWwlHeJNahb[XtSmckD{JSqdqXY[eUkdUMjO]FGm}HJ
d~~vVB`pTEr`eFc^QK[\\BaxIEu[KtrHdLYPrToiahYUiTUbQfYZQ\\akHLqliMigmMSjPctKqdxduHi@dI^Q{kwYNMJH{SshUUepqcxdmSqFSVMIj
d~~vVBOo\\PslegdSqNS[qatiFd[K^bLhDbXIVOJiqy_ITEvRKuWQXpvgyUZAL[X\\LPmBkszCopfBjKPcmVYWkW|VLIqxQ\\hR[df[B`l^QQElFUHr
d~~vFFarDQRQeUeJQdKMr`jiDukFmbBrHXaiTckqiYgIUjLRgrEQrMMhFc~IIuV[LpHiKsiY{`c|QipbMMuKmLJQ{JTFXPXXbdEudVQ`tpEo|\\aL
d~~vVBPpLQsreEc{qH{ZCalMFHsLKzJDd`UjUIJikeLiTsYR`\\TQsuHhNafQMpYYM_nYKtDwz@howixfILJSkZFrBIyQuDHD}a\\[bhqPmiFLYOm\\
d~~vVB`pTDr`eIdPqYcS|a[yFbsLyRKbpWrTSuoieZGiSVZRXFBRTcdhTh\\QH|JRMUiA[swUmHh\\Qk`bJfJWmBNL[IxHkSxQyrsLcxYi\\WFcJkjd
d~~vVB`pdIrKeSdJQS[TvaNiFVCMXZBdX[IiU`RqhbeiJq^Qq\\[Q^QIg{eSqLeXbLQySkraehPdwohxczJMKmSjHhJIF}``XMjHbdXYRjdFTdAzk
d~~vVB`pTHraeIcpqJ{VIalaFY[LRrD^@YWqToXahG}iMYlRSqhQel]HLd^QLmQeMQrEwuAnm@dqTgpbhpQ{laqRTJFSrqhUhYhLcxikVgFJdLKj
d~~vVBPolQSbeLdOq\\K\\QbFyFTsF{bMMDc{gUR`apihiR\\IRUFDQsYygsumqJQvwLkE`ctRErHcZdzXbxI[Ojako{IetZDXRMqVVBodzJKFIkwxT
d~~vVB`pdBr`eQdHqUcS|a[yFbsMyRHbpXRTSomqduDiTkbRXFDRJcuhYhSqI|JJMRI|CvAePpguqlHbx`TKmYKMYIiTxZ`TNQRjCwi~PLFKJir[
d~~vVB`pdIrHeIcpqU[Xua\\iFdSKxZDeT[DZTWhaez?ITo~RQimQs\\KhFqhyJiroMTBsWs`vihg~AbpbppYWmckIuIqsuf@TXdifcxXkw[FcfFE\\
d~~vFF_qlRRWdcdJqL[Wsal]FKsJkjJ@t[WsUPlQlG\\IY[[RJouQquFgmLfIDyjkMLPdKuH\\LXdLro`bscr[mQlQkJPUxY`TTL]TczwCU]EVIz`X
d~~vFF_rLTRQeQdTq[c[T`lMDjkB}bJCtWhsTRHydddITh]RSFmQthUHWzKqLuGZMHbrov@qMXk[WtpbfRPCkdt`{IuRHrPRxCdnCri^G]FEmTTU
d~~vFF_qlTRgddcxQL[[RbEeDt[B|RJC\\XG|UKyAi`liV_tRJSuQpUtgxtEiLfbDMHkxSuPYLXhRYjHeUVsGl[aIuIslUQhRiX`zCtqbtJEfpXc{
d~~vVB`pTHRJeEdcq[[XtaxQFMkDyrDuDYA^TTHyhS\\iUkPRfEBQ\\dXHL\\JQMRhNMRob[slLdPeXfcpbdp[Km_u\\GJSUkNXS|IlJcyXhX[FH]Sxh
d~~vVB`pTDR`eFc\\QL[]BamuFUSLxJHtHYPrTgiaiyOiXUbQfWzQ\\akHLqliLIymMKrPcslQdxeo\\YXeNJaclQqVKJRMQsxVIKtRCrZNClFGN}Ie
d~~vVB`pTDR`eFc\\QL[\\BauuF[cLkjHtDYPtTojAhyOiTURQfXZQ\\cjHLpmIMIulMXP`ksZXcxeo\\YXeNFaclQsVKJRMQsxTeUsRCtifKlFGN}Ie
d~~vVB`pdIrGeKdhQR{XkareDncFqrBl`XIfUJQihgkiNTBRaNJQtPygylIaLEzdLobiKtLXFPdFU]XcxfowkhrqaJFbUYhVHg\\RDVWaijFSshZJ
d~~vVB`pTDR`eWeFQM{Tu`sqFM[LxRHrHYQNTgUaiwgiX\\BQfgzQ\\SkHLhliLLimLJah[rSshXeRNiH`ursWmPxC{JUcbqhYMYeed[dRSlFGl}Gl
d~~vVB`pTDR`eWeFQM{Tu`teFJKLxJHrHYQNTgTaiwoiX[bQfgzQ\\SkHLhliLLqmLJah[rWqlHeJZah`ursSmPxC{JSpdqXY[iUkd[dRS]FGl}HJ
d~~fNB`vDeRDdpdMPc{VKak]D\\SEtZTHLXJaTbFAedUiKxnRTLMQ]EkGuYkiLZFeN?l{WsuITXdRptPbamS{nBWeTJQZVQHSw^LLCns@[rEfsQ[\\
d~~fNB`tThRge`cupYcR]aMMEukLVRUDTYHiUMhIdayIKw|RdUIRJKvg{qUQIszhNCeqKuKslXd[Yt@bhTL[lLLeQJKpdqXVBhpXcZ]IYyDVWuYi
d~~vFFarDQRSeTeMQpSMy`lYDjkB|bBsTWhfTXDiiRqiY[PRTBlQjhFHRfLYLejILbIxcs]TPxdbdhHbMY\\KnAsarJKiuOhXYc]rdZHaxqEpu]EL
d~~vVBOq\\HsLebeTQsKZI`uiENsFdrIsLbkcTWNQgmMITxBRHkyQov\\hVAvaMjP[MPimgtHYlhfKeg`dbNQKmS[WzJa[pl`PzQmRbfRCY{EUx[Md
d~~vVB`pdIRIeJdUQTKXtaxMEvcE}RBxDWbfUFYYhkeIXUTRoRjQusDGtTjYJgxiLcMxCtMKUxfJGY`deSr[mMF`yJIUmcxSxi{KdMYkXhFP]Qyh
d~~vVBOrDJSMeZdoQUsURa\\UExsK}RFGxbTaUMEyiMeIMLdRgbrQukBGteVYJuJaMJTNGudh@pgpuyHeTNkCl[KFlJDlYe`TUTM{bg^EUmEdpuVW
d~~fNB`vDeRSdJcxPiKX\\aUeFTkDvRT@tXMcTO}YhiciXJjR`bzQ]QigvQciFlF`MGxxgtYaMXheYbPcw^ocnFGRUJa[mYXRgwXzclelWwEf[P\\h
d~~vVB`pdIrEeJcqQW{ZBbFUEysFmRDdTWjXT_ZyjEKiZkCRRafQlTBhJUmYJhrWMSUqWsc|VHg~ARpbwLhWnCqQrIqjRf@TYXqfctY[wsFcdjE\\
d~~vFF_rLTRHdSdHqT{UiasmExSJ[ZFMD]?mUatQbsSiMebRPR|QNYYgx]FILhfHMGm|CuTXHPiWlZXfBX[Gl]_EpJIUenXRejBVCrTixsEf`}DY
d~~vVB`pTHraeSchqF{VIaraFH{LsrDZPYWsTgXaiG}iMY\\RIrXQek}HMdfQMmQeMQjVOtJSjPfDT`hcyVXKmREUhJHkqxhRy_bzCyekbUFJEleb
d~~vVB`pTDr`eFc]qKk]BakiFU[LXrHdXYPrTgqaihSiXYbQfYZQ^_kHKq|iLXimMImRKslFe`exHQpeD^iKlWYNLJP{SsXVIWtKcrY^DRFKVKVi
d~~fNB`vDeRWeJdIpg{To`k}DtSExjXBLUTaSrRQbeLIFR]RQkrQxUMhSumaMtOtMSNEKuEN]HjHpMXdRfPsmJSjkIlaqTPQrViPcnoceVFFTSst
d~~vVBPqTIsdeFdWQT{\\aad]FFKFsjFKhaVhUHbqm@[iVKURSxIRNBDgtU\\YIyrwMQqmKssYhhgenkHepYYKmKq]QIxPhrHRRqfVBpYgnIE\\kQd\\
d~~fNB`vDqQwclckpksTYai]D]KIrjLA\\YErTLFAeXViXXbRX[DQ[jXHFQ~QMqdMN?Z|_siqtXbieqHb]JDomMTFeItFKUpUfC\\TcvTBEjFFYQsx
d~~vFFarDQrSeSdRQc[RZ`myEuSE|JBfDYIeULKqiQli[VDRHrYQfUXgyMmIJwS{LdPrOuKippb]JDh`syy[nA[YdJPkpvHXphHsdTL^PDEtqDMj
d~~vVB`pdIrHeIcpqU[Xua\\iFdSKxZBiT[DZTSxQez?ITotRQimQwLlhFqjqLerWMcbtGsmbTPhBnTPbppYSmckIuIqsqv`SzbbJCxXerLFTFEV[
d~~vVB`pTDr`eFc^QK[\\BasiFK{LkrHdTYPtTojAhYYiTURQfYZQ^`KHKq|iMicmMXI`ssYtdXeuDh@eI^P{lW[MmJP{SkhTUqqictc}XQFKUmQj
d~~vVB`pTDr`eFc]qKk\\BasiFK{LkrHdTYPtTorAhXYiTYRQfYZQ^`KHKq|iMhcmMXI`ssYtdXeo\\XXeNF`cl\\OIrJOvTjHTTqqjCtg}XIFKUmQj
d~~vVB`pTDr`eFc^QK[]BakiFU[LXrHdXYPrTgiaiiSiXUbQfYZQ^_kHKq|iLYimMIuRKskfe`eo\\YXeNJaclYoVCJPMquxVIWtJCrY^DLFKVKVi
d~~vVB`pdIrEeJcqQW{ZAbF]EysFmbDdTXPZTWxIhHzIZk@RRcbQlTDhJTmYLUU{MIuP[u@vJhg}FeHbwLXWnCiQtIqlZ_`TYXqfcmfIhUFcdlE\\
d~~fNB`vDeRKdJckPgsXfarUE|cEvRT@tYJcTTQah[YiYs[QhX}Q]ckg{ZDiIpzwN?y}GvDoU`bRjax`ue[gmMWrTJUHazPRiXHrcuoyhTEfFRXd
d~~vVBOpLRSmeEcwqVS[MatqFXsJXrKsTb`qUZDAmBMIiTeRLsIQkF|HJU^QF]Q{MPijosjRdPdjR`@amir[lXKeeInHAvXK\\jksBofReuFIRuqi
d~~vFFarDQRKeTdJQTSXr`uMFVKD~BHtDYXITpKahFYIJh^QqxYQkdmHMfBqJYjeMJJI[uPeqhfEpY@atii{mKN\\GJQsexhTiiLNCmp[FqF`m[cj
d~~vVBSqTKSMedcwQL[Yra^QEmkK}bEZ`_}bUJIyebKiRXlROlmRKVXg~@RANKiLMRFFctUdH`iUTNXhidWomDNZDIwyGkxTphRYbbVIemEhss^a
d~~vFFarDQrSeQeHqecM\\`mqDrsEzRBeLXHqT_tyelaIVHfRdE{RWjGhFsZIJYpZLaifWtPjgPh[qdhbXNMSnDEP{JFTReXTphhLDS^LXbEtbBpy
d~~vFF_rLTRPeSdRq[c[d`lMDjkB}bJITWhsTTHidiTiTU[RQF|QthTHWzLQLuGZMWjAkuB\\l@hLehpesS{WmKUZ]I[[yRHP{ZbMCzMEEZFFYPuT
d~~vFF_qlRRIeIdpqqcXX`quDq{D~BJGl[GyShmQbkXiL[]RcuTRPpyHZDeiLqdUMcby_uIfPxhyOphfBhWokrcFbIrkEtXTIvbVCjd\\pUEVTPno
d~~vFFaqTPRgebcuQMsXr`quEuKHzJHsL[`YTEmQdZCiMhnRRBiQsi{hUUdQM]atMePeouBjh`ibiDxbTXlSmS[[kIZMRphQ}FHjC{eUJLEhtXUd
d~~vVBSqLISMeFd`qX{Uaa^UFiSLpjFQpbUEUQkqgqti[dfRPtMQmhOgr\\LiJjEeMUIiStRT_xdJfUP`{iyKmSqStJbRBuXX[VdDBkF_|tEgr|FE
d~~vFFarDQRSeRdaqM[Xp`vEEvSBzRHrDYXIUTKahMUiLUkQwTnQNbZGy[eIM[qxLSbj_skUsxehYiPdRprKlawJhJRPsxhTlF@xDRYjRXF`]Xcm
d~~vFF_qlTRWdadLqMSYVaZMFUcHyZJDd[SjVAbaeqciLTfQhuSQ\\pTgyNFQLWn[MK\\BcuckQxeMV[PbZErGlO^XMJRTH]PStNdUcvXCkuEfkYTX
d~~vFF_rLTRHdXdIqYc[baleFJkBzbJ@lXPeUHZYkW]iSZ\\QupHQjkTgyjBQJ{DRMoejCuLodpdrCtPblQLKlFRRiJFBz`XRQz`yCuTeJuFElQuq
d~~vFF_rLTRHdQdHqU{UiasmExSJ[ZFJDXRLUJBimCkiVU@RaqxR`\\UgmdQyB}bwMGmvOuLWUpignHXfBXpGl]_HpJKUqfXRUhNVCrTmJsEfHz_{
d~~vVB`pdIrGeIdhQR{X[ateDvcFqrBhXX[aUKdyhdqILwTR`TtQqyRgxUeYLipXLobbgtLXPpdFV`xcxe{WkhrjAJFbXehVHhPrDVWaijFSRmRJ
d~~vVB`pTDR`eWdaqMsTsaV]FVSLzBHrPWsYTVDAeVOiTenRHrYQspxHRsZYNAtsMUQmOuQqgpeJZIh`ujd[mO|MKJReS\\`VHKdvClotxeFG{tUM
d~~vFF_qlRRIdedRqLc[Tah]ErKJhjJBX[AzUdLQdRXiMwTRMUBQYd|GytKQMYcvNHB_{v?u]HdtDPpdMqisk\\FwQIsUx`xU[XZXCfuIslEUxSzc
d~~vVB`pdIrEeJcqQW{ZAbE}E{sFmbDdTXPZTXXIhDzIZ[@RRcbQitThJdmYLiS{MbPiktSrE`hUUbx`yjYWmDxRTIwNBN`R{PgbcxS~PDFcdlPf
d~~vFF_qlRRoeHdaqL[Ye`tMD{sD}RJEdYXgTSYqhwKiWs|RHNXQk{EhLp]QMUhZMQMfosqkopfKoRxdanK[mLER|JEezF@UlIiHctlLWREVT]Gr
d~~vFF_qlRRgecdKqL[Px`vaFFsLYrLAl[AzURTQfHLIUqRRUWiQij]GmlAyIszkLeLBcsmhDxebr`PbUTwcmJEVhJLFIYxULfLLDMwhQjEfQur`
d~~vVB`pdIrJeHdWQF{Ueaq]ErSL[ZDTL[AzTEUyfESiYklRXBgQl[ShJpjqJt`UMMdEKtFTR`ePzKxdhSu[mJhHsJKZHiXRYfiOcyqTanFbPbui
d~~vVBPpLQs[eIdUQW{YLaeyE|SLkrG|PbqIUc[apgyio{kRRErQYtLg{LYYEtjwLUKkcsa|hhcY\\}Xb]Epcn@[gtJDs|OXTxIbWbtOovLE\\YJaN
d~~vVBPpLQsoeLchqNcYZaqqFUkLqrG}``lJUOnYlHTiRK}RwD`QfiRhMyCYMaypMc[dKtYIHxiJXNXfUIKgkqNqIInHIMXFLeuZBdNHY]FBdnhS
d~~fNB`tThR`eoclPikTVaVeEyKFNJTGt[IqUKpyeiqITMdRphFQZBjgrh]IJdrHMcr@[tfAhXe\\ELpap^wCmOvhLJHZTfPRr_fTCxZFSjDNdUdi
d~~fNB`vDeRCd`c]pjcYNaiuE{KFlJTKdXI\\TbiAhmHIUJYRSFlQxJMGl[^QEzayMJIfgvAqlHjIgmHa{NccmLTIyJKySWpUeSUzcfFlbiEeXxXk
d~~vFF_qlRROdddSqTkYZa\\UEycJ[ZLJP[_uUpBibu`IKt\\RFLPQNougyMUYMSy{NEa`ktLFZ@d\\_rpbbWl[kb\\pRItdJ`XUVFJPcub\\DqEeZ]FB
d~~vFF_qlTRWdcdJqMSYfaZMFMcHyZJBL[SjVAbaeqciLTfQhuSQ\\pTgxNNQLgl[MPLuctdWLPddUsXd^@LomI\\eUJMLC^PQufYRCypUKzEfXYXk
d~~vFF_rLTRCdTdRQTk[iapmDykFubJJPZEaUIUakThiUpYQvPHQ[N]Gr\\JqJInsMQbvCv@[V@dhg[xbfDbKmOz_zJJbKlXQ}aVUCtq\\gbFEXxrH
d~~vFF_qlRRQeIdpqhcXh`quEq{B~BJHL[GySkwid[ZIKvJR`pyRSuTHZDeqJqdUMWt@kuYcXPha^`PegtW{k]JFfIol{rPTYrqCctmAvdEVXQ^a
d~~vFFaqTPRcedcmQLsYr`taEj[IzRHpT\\@UTElQeZCiMhnRJBiQqmYhUS}QLm_uMErRov?{YhkUVa`bfDD{mTRG{Ir`nGhRwokmckukjMEh]XXi
d~~vFF_qlRRgeadKqL[Px`vaFFsLirLEh[AzUTTAfHLITqZRUWiQkjMGllIyIszkLaMlWsxKXXefCkpbhrOkmStBjJJ`bthUQnsWDKx]KZEfqRhY
d~~vFFarDQrSeQeHqecMl`mqDjsEzRBedYIeToVIcyfiM[hRPkwRKR{hNdAqL[X\\LcixCtHi]`h[qUhbXNbSnDEF[JFTUMXTphYLDS^MTbEteDYy
d~~vVB`pdIrJeHdWQF{UUaq]EuKLejDTd[A|TEVYfEWiYk\\RXBgQl[ShJpZqJt`UMKYcwuIjIxekgqxbWnkSlRQcyJJpUWHTpXWrcwlkwuFbSbtU
d~~vVBPo|QScf@eNQRkR\\`suFMcLsZGyT`mRU_myjPKib[kRTLUQqrJHUqgyLJpyLwF@KrDlrHdlDRHatqxSmWqeYJTqAsxTYMpqbdJX\\sE[plbM
d~~vVBOq\\KSlfGcuQK{UNaeeE{kJuRI`taz`UINQiUSi]``RTTEQjWmgxUnaLKvMMRItSu`VQPeFX[x`yrwGkUljBIxcbXXRsLd[bqKwleFFsHmR
d~~vVBOqTLSMfOeLQ\\kTs`tmEnCIujJghdhITdBahLeiUXeQwT{QrhEhNSTiKrrYMFSmSrWfSheFe[hb[pmSmDiyaJFpP[xTKzXXBg\\kZ`FMMSh\\
d~~fNB`vDeRGdMdHpo{TYa]MF\\SFlRTJDXMoTbUQhati[[cRTJDQsTzGlo~QDtrkMIZRgvCi{@dgk[xa}EecmIqjjJWuDpXXkj@kcjLlJhEebtZE
d~~vFF_rLTRCdTdRQUs[[ap]DxkFubJIpZDaUIeakRhiUhYQv`HQ[N]Gr\\JqJKnsMQjSku_msXedeYPb]G}CmS[MVJSqkXXPzFPtctuK[iFETxr`
d~~vFFarDQRFdodQqUKX]a[mF[kD~BHpdXHjUKyAkiLIKr\\QxTFQv_kGtRnIIrimMahtctckdPdZ_rha{YxSmQYL]JIRmjHUbrSFCmwYWjF`lWzB
d~~vFFarDQrodQcZQF{UUalMEq[JmJHThXENUK\\QlEoIY[fQfSzQ]amGyeYQJZRRMGmygtPYXhepXHxdYNeKlD\\sSJMPbehVLCjPcrtHwlFbdE[u
d~~vVB`pTDR`eKcmqLcYxatqFekKvbKpTXTaTgXiediIFtJRHetQqdmhViDaJYZFMQixStbQIxg}JQ`eYo}KkySTiIhhyh`RbrcFcy`udmF_^UNI
d~~vVBOp\\WsLdSc|QT[[MasmHmSLXZE\\DauTUOjypXqIkIzRLEmQmXKGz@piMNaVMXbA[uaeaxkItjPazPtKlHsVTI{QpbHHtrYTbbwYZQEetZHT
d~~vVB`pdBR`eQcuqMcXxalqFekKvbHsTWlbToXiddiIJtJRPetQvSJHTQvQJiXFMS{AkuMELphqohxdJVSwlQf`[IwMdpxSxZhTCxijXHFGv]Ol
"""

using Serialization
using Base.Threads: ReentrantLock

progress_file_set = "progress_set.jls"
results_file = "all_results.jls"

processed_indices = isfile(progress_file_set) ? deserialize(progress_file_set) : Set{Int}()
results = isfile(results_file) ? deserialize(results_file) : Dict{Int, Int}()

g6_lines = split(g6_lines, "\n")

# Build a list of indices to process.
indices_to_process = [ idx for (idx, line) in enumerate(g6_lines)
    if !isempty(strip(line)) && !(idx in (isfile(progress_file_set) ? deserialize(progress_file_set) : Set{Int}()))
]
@info "Indices to process: $indices_to_process"

const progress_lock = ReentrantLock()
results_list = []

@inline function save_progress(idx, res)
    lock(progress_lock) do
        processed_indices = isfile(progress_file_set) ? deserialize(progress_file_set) : Set{Int}()
        push!(processed_indices, idx)
        serialize(progress_file_set, processed_indices)
        results = isfile(results_file) ? deserialize(results_file) : Dict{Int, Int}()
        results[idx] = res
        serialize(results_file, results)
        push!(results_list, (idx, res))
    end
end


for idx in indices_to_process
    if idx in (isfile(progress_file_set) ? deserialize(progress_file_set) : Set{Int}())
        @info "Skipping already processed index: $idx"
        continue
    end

    @info "Processing graph $idx: $(g6_lines[idx])"
    g = Graph6._g6StringToGraph(g6_lines[idx])
    A = Graphs.adjacency_matrix(g)
    ng = NautyGraph(A)

    # Build checkpoint and result file paths.
    ckpt_file = joinpath("experiments", "candidate_checkpoints", "checkpoint_$(idx).jls")
    res_file  = joinpath("experiments", "candidate_checkpoints", "final_result_$(idx).jls")

    res = asymmetric_depth_checkpoint(ng, false, true, 17, 17, ckpt_file, res_file, idx)
    @info "Processing graph $idx: $(g6_lines[idx])"
    @info "Result for graph $idx: $res"

    # If further processing is needed, sort the flushed hash batch files.
    if res != 17
        sort_input = joinpath("experiments", "candidate_checkpoints",
                              "hash_batches_$(idx)_batch_*.txt")
        
        sorted_output = joinpath("experiments", "candidate_checkpoints",
                                 "sorted_hashes_$(idx).txt")
        cmd_str = "sort -n -m $sort_input -o $sorted_output"
        run(`bash -c $cmd_str`)
    else 
        save_progress(idx, res)
    end

    if res != 17
        dups = check_duplicates(joinpath("experiments", "candidate_checkpoints",
                                      "sorted_hashes_$(idx).txt"))
        if !isempty(dups)
            @warn "WARNING: Found duplicate hashes for idx $idx: $dups"
            save_progress(idx, res)
        else
            @info "No duplicates found for idx $idx in sorted file."
            res += 1
            save_progress(idx, res)
        end
    end
end

@info "All results saved in $results_file"
@info "Results: $results_list"