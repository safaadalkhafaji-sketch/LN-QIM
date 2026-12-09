%% ======================================================================
%  revision_experiments.m  -  experiments requested in the first review
%  (IJIES paper 20268291, LN-QIM).  Every placeholder [E#-...] in the
%  revised manuscript and in the response letter is filled from the CSV
%  files this script writes to ./results_revision/.
%
%  E1  (R1-1)  predicted vs measured shift of the normalized coefficient
%              under gain fields, for flat / textured / border / wrap regions
%  E2  (R1-2)  copy-level decomposition: decision-boundary crossings,
%              floor, clipping and the effect of the soft sum over copies
%  E3  (R1-7)  fixed-point iterations T = 1..8: mismatch tail, clean and
%              noisy decoding, clipping, 8-bit quantization, PSNR, time;
%              activity of the 1e-3 lower bound on the denominator
%  E4  (R1-8, R2-4)  main protocol with all keys: number of erroneous bits,
%              complete-recovery rate, BER per bit plane, logo PSNR,
%              paired per-image differences with cluster-bootstrap CIs,
%              per-image / per-key output files
%  E5  (R2-2)  matched-distortion frontier over ALL test keys: test-set
%              aggregate and per-image targets, targets 35/36/37 dB,
%              paired differences with cluster-bootstrap CIs, and a
%              deployable comparison (step frozen on the tuning set)
%  E6  (R2-3)  controls that vary one factor at a time (symmetry, support
%              dimension, statistic, scan wrap) + ramp directions/slopes
%  E7  (R2-1, R2-4)  NDM competitor, payload compositions and embedding
%              densities on an additional independent image set
%  E8  (R2-5)  worst-block PSNR vs block size and block offset, local SSIM,
%              crops for an optional reader assessment
%  E9  (R2-4)  step chosen per image for a target PSNR (side information),
%              DIV2K set and original test set
%
%  Core functions are copied verbatim from watermark_eval.m (v6); new
%  normalizers are added as separate branches ('ctrl', 'ndm', RDM without
%  scan wrap), so the original methods reproduce the published numbers.
%  CHECK BEFORE USE: E4 with the first key and E5 at 36 dB / first key must
%  reproduce Table 2 and Table 4 of the first submission exactly.
%
%  Requires MATLAB R2018a+ with the Image Processing Toolbox.
%% ======================================================================
clc; clear; close all;

%% ---------------- paths and switches ----------------
dataDir    = '';                    % folder with the 29 hosts ('' -> folder picker)
extraDir   = fullfile(pwd,'extra_set');   % DIV2K set built by select_extra_set.m (E7, E9; skipped if missing)
wmPathFile = fullfile(pwd,'wm_letters_16x16.png');
outDir     = fullfile(pwd,'results_revision');
runE1 = true;  runE2 = true;  runE3 = true;  runE4 = true;
runE5 = true;  runE6 = true;  runE7 = true;  runE8 = true;
runE9 = true;                       % per-image step for a target PSNR (E9)
e9IncludeTest = true;               % E9 also on the 20 original test images
targetPSNR = 38;                    % E9 target (dB)
nBoot = 10000;                      % cluster-bootstrap replicates (images resampled with their keys)

tuneNames = {'4.2.05','4.2.07','kodim01','kodim02','kodim10','kodim14','kodim22','kodim23','kodim24'};
testNames = {'4.2.01','4.2.03','4.2.06','kodim03','kodim04','kodim05','kodim06','kodim07','kodim08', ...
             'kodim09','kodim11','kodim12','kodim13','kodim15','kodim16','kodim17','kodim18','kodim19', ...
             'kodim20','kodim21'};
tuneKey  = 999;
testKeys = [2024 3031 4047];

if isempty(dataDir), dataDir = uigetdir(pwd,'Folder of the 29 host images'); end
if isequal(dataDir,0), return; end
if ~exist(extraDir,'dir'), extraDir = ''; end   % no DIV2K set: E7 and E9 use the test set only
if ~exist(wmPathFile,'file')                    % watermark not in the current folder: ask for it
    [wf,wp] = uigetfile({'*.png;*.bmp;*.tif','Images'},'Select wm_letters_16x16.png');
    if isequal(wf,0), return; end
    wmPathFile = fullfile(wp,wf);
end
if ~exist(outDir,'dir'), mkdir(outDir); end
fprintf('Data: %s\nWatermark: %s\nResults: %s\n',dataDir,wmPathFile,outDir);
tuneFiles = resolveFiles(dataDir,tuneNames);
testFiles = resolveFiles(dataDir,testNames);
wmRaw = toRGB(im2double(imread(wmPathFile)));
M = methodList();
dCache = fullfile(outDir,'selected_delta.mat');
fprintf('Methods defined: %d\n',numel(M));

%% ======================================================================
%  E1 (R1-1): predicted vs measured shift under gain fields
%% ======================================================================
if runE1
    e1M = {'ln5','ln9','ln15','rdm10','rdm25','rdm50','rdm100','rdm50nw', ...
           'c_one2d_9_mean','c_sym1d_51_mean','c_one1d_50_mean','c_one1d_50_rms'};
    e1A = {'ramp_diag_0.8_1.2','ramp_vert_0.8_1.2','ramp_horz_0.8_1.2','vignette_0.7'};
    clsName = {'mid','flat','textured','border','wrap'};
    rows = {};
    for im = 1:numel(e1M)
        m = getM(M,e1M{im});  P = m.P;
        delta = getDelta(m,tuneFiles,dataDir,wmRaw,tuneKey,dCache);
        mg = delta/4;
        acc = cell(numel(e1A),5);                     % [attack x class] -> [dzM dzP dzU]
        for k = 1:numel(testFiles)
            H  = buildHost(testFiles{k},wmRaw,P,testKeys(1));
            Iw = embedStore(H,delta,P);
            used = usedSlots(H);
            LLh = llCoeffs(rgb2lum(H.I),P.level);
            LLw = llCoeffs(rgb2lum(Iw),P.level);
            z0  = toQDomain(LLw,P);
            cls = regionClasses(LLh,P);   cls = cls(:);
            for a = 1:numel(e1A)
                G  = gainField(size(Iw),e1A{a});
                Iu = Iw.*G;  Ic = min(max(Iu,0),1);
                zM = toQDomain(llCoeffs(rgb2lum(Ic),P.level),P);   % measured (pixel domain, clipped)
                zU = toQDomain(llCoeffs(rgb2lum(Iu),P.level),P);   % exact model without clipping
                rel = predictRelShift(LLw,G,P);                    % first-order prediction, Eq. (14)/(15)
                dzM = zM - z0;  dzU = zU - z0;  dzP = z0.*rel;
                for c = 0:4
                    s = used(cls(used) == c);
                    acc{a,c+1} = [acc{a,c+1}; dzM(s) dzP(s) dzU(s)]; %#ok<AGROW>
                end
            end
            fprintf('[E1] %-16s %2d/%d\n',m.label,k,numel(testFiles));
        end
        for a = 1:numel(e1A)
            for c = 1:5
                v = acc{a,c};
                if isempty(v), continue; end
                rows(end+1,:) = {m.label,e1A{a},clsName{c},size(v,1), ...
                    median(abs(v(:,1)))/mg, median(abs(v(:,2)))/mg, median(abs(v(:,3)))/mg, ...
                    corrSafe(v(:,2),v(:,1)), median(abs(v(:,1)-v(:,2)))/mg, median(abs(v(:,3)-v(:,2)))/mg, ...
                    100*mean(abs(v(:,1)) > mg), 100*mean(abs(v(:,2)) > mg)}; %#ok<AGROW>
            end
        end
    end
    T1 = cell2table(rows,'VariableNames',{'Method','Attack','Region','N','MedAbsMeasured_margin', ...
        'MedAbsPredicted_margin','MedAbsUnclipped_margin','Corr_pred_meas','MedAbsErr_pred_meas_margin', ...
        'MedAbsErr_pred_unclipped_margin','PctMeasuredBeyondMargin','PctPredictedBeyondMargin'});
    writetable(T1,fullfile(outDir,'E1_shift_prediction.csv'));
end

%% ======================================================================
%  E2 (R1-2): copy-level decomposition (boundary crossings, floor, clipping, soft sum)
%% ======================================================================
if runE2
    e2M = {'ln9','ln9f50','rdm50','rdm100','glob'};
    e2A = {'offset_0.02','offset_-0.02','gamma0.9','gain_1.1','gain_1.5','ramp_diag_0.8_1.2','vignette_0.7'};
    catName = {'floored','clipped','other'};
    rows = {};  rowsB = {};
    for im = 1:numel(e2M)
        m = getM(M,e2M{im});  P = m.P;
        delta = getDelta(m,tuneFiles,dataDir,wmRaw,tuneKey,dCache);
        c = 2^P.level*0.5;
        for a = 1:numel(e2A)
            C = [];  nb = 0;  eSoft = 0;  eMaj = 0;  eSoftMinor = 0;
            for k = 1:numel(testFiles)
                H  = buildHost(testFiles{k},wmRaw,P,testKeys(1));
                Iw = embedStore(H,delta,P);
                LLw = llCoeffs(rgb2lum(Iw),P.level);  z0 = toQDomain(LLw,P);
                [Ic,Iu] = applyAttack(e2A{a},Iw,0);
                if isempty(Iu), clipPix = false(size(Iw,1),size(Iw,2));
                else, clipPix = any(Iu < 0 | Iu > 1,3); end
                clipCoef = llCoeffs(double(clipPix),P.level) > 0;  clipCoef = clipCoef(:);
                LLa = llCoeffs(rgb2lum(Ic),P.level);
                flo = false(numel(LLa),1);
                if strcmp(P.method,'gaininv') && P.mFloorFrac > 0
                    mm = localMean(LLa,setfield(P,'mFloorFrac',0)); %#ok<SFLD>
                    flo = mm(:) <= P.mFloorFrac*c;
                end
                [zA,softC] = softCopies(Ic,H,delta,P);
                mp = H.M*H.M*3;
                for p = 1:P.B
                    idx = H.slotMap{p};
                    bE  = double(H.bitsEmb((p-1)*mp+1:p*mp));
                    sc  = bsxfun(@times,softC{p},2*bE-1);         % > 0: copy decides correctly
                    dz  = abs(zA(idx) - z0(idx));
                    ct  = 3*ones(size(idx));  ct(clipCoef(idx)) = 2;  ct(flo(idx)) = 1;
                    zone = 1 + (dz >= delta/4) + (dz >= 3*delta/4) + (dz >= 5*delta/4);
                    C = [C; ct(:) sc(:)/(delta/2) zone(:)]; %#ok<AGROW>
                    sumS = sum(sc,2);  nWrong = sum(sc < 0,2);  R = size(idx,2);
                    nb = nb + mp;
                    eSoft = eSoft + sum(sumS <= 0);
                    eMaj  = eMaj  + sum(nWrong > R/2 | (nWrong == R/2 & sumS <= 0));
                    eSoftMinor = eSoftMinor + sum(sumS <= 0 & nWrong < R/2);
                end
            end
            for t = 1:3
                v = C(C(:,1) == t,:);
                if isempty(v), continue; end
                rows(end+1,:) = {m.label,e2A{a},catName{t},100*size(v,1)/size(C,1),100*mean(v(:,2) < 0), ...
                    mean(v(:,2)),100*mean(v(:,3)==1),100*mean(v(:,3)==2),100*mean(v(:,3)==3),100*mean(v(:,3)==4)}; %#ok<AGROW>
            end
            rowsB(end+1,:) = {m.label,e2A{a},100*mean(C(:,2) < 0),100*eSoft/nb,100*eMaj/nb,100*eSoftMinor/nb}; %#ok<AGROW>
            fprintf('[E2] %-16s %-20s done\n',m.label,e2A{a});
        end
    end
    writetable(cell2table(rows,'VariableNames',{'Method','Attack','Category','PctOfCopies', ...
        'PctWrongCopies','MeanSoft_over_halfDelta','PctShiftBelowQuarter','PctShift_q_to_3q', ...
        'PctShift_3q_to_5q','PctShiftAbove5q'}),fullfile(outDir,'E2_copy_decomposition.csv'));
    writetable(cell2table(rowsB,'VariableNames',{'Method','Attack','PctWrongCopies','BER_softSum', ...
        'BER_majorityVote','BER_softSum_minorityWrong'}),fullfile(outDir,'E2_bit_level.csv'));
end

%% ======================================================================
%  E3 (R1-7): fixed-point iterations
%% ======================================================================
if runE3
    e3M = {'ln5','ln9','ln15','ln9f50'};
    iters = [1 2 3 4 6 8];
    rows = {};
    for im = 1:numel(e3M)
        m = getM(M,e3M{im});
        delta = getDelta(m,tuneFiles,dataDir,wmRaw,tuneKey,dCache);
        c = 2^m.P.level*0.5;
        for t = 1:numel(iters)
            P = m.P;  P.fpIter = iters(t);
            v = struct('relMed',[],'relP99',[],'relMax',[],'mgP99',[],'mgMax',[],'errClean',[], ...
                       'berJ30',[],'berNoise',[],'clipPct',[],'q8rms',[],'psnr',[],'wb',[],'tEmb',[], ...
                       'boundW',[],'boundG',[]);
            for k = 1:numel(testFiles)
                for kk = 1:numel(testKeys)
                    H = buildHost(testFiles{k},wmRaw,P,testKeys(kk));
                    [Iw,info,If,preClip] = embedStore2(H,delta,P);
                    used = usedSlots(H);
                    LLs  = llCoeffs(rgb2lum(Iw),P.level);
                    mSto = localMean(LLs,P);  mSto = mSto(:);
                    rS   = abs(info.m(used) - mSto(used))./mSto(used);
                    dz   = c*LLs(used).*abs(1./info.m(used) - 1./mSto(used));
                    LLf  = llCoeffs(rgb2lum(If),P.level);
                    v.relMed(end+1) = 100*qtile(rS,0.5);  v.relP99(end+1) = 100*qtile(rS,0.99);
                    v.relMax(end+1) = 100*max(rS);
                    v.mgP99(end+1)  = qtile(dz/(delta/4),0.99);  v.mgMax(end+1) = max(dz)/(delta/4);
                    v.errClean(end+1) = sum(extractQIM(Iw,H,delta,P) ~= H.bits);
                    v.berJ30(end+1)   = 100*mean(extractQIM(jpegAttack(Iw,30),H,delta,P) ~= H.bits);
                    rng(100*kk + 7);
                    v.berNoise(end+1) = 100*mean(extractQIM(imnoise(Iw,'gaussian',0,0.001),H,delta,P) ~= H.bits);
                    v.clipPct(end+1)  = 100*preClip;
                    v.q8rms(end+1)    = sqrt(mean((LLs(used) - LLf(used)).^2))/delta;
                    v.psnr(end+1)     = psnr(Iw,H.I);
                    v.wb(end+1)       = localPSNR(Iw,H.I,64);
                    mRaw = localMean(LLs,setfield(P,'mFloorFrac',0)); %#ok<SFLD>
                    v.boundW(end+1) = 100*mean(mRaw(:) < 1e-3);
                    mG = localMean(llCoeffs(rgb2lum(min(max(0.5*Iw,0),1)),P.level),setfield(P,'mFloorFrac',0)); %#ok<SFLD>
                    v.boundG(end+1) = 100*mean(mG(:) < 1e-3);
                    if kk == 1
                        tt = zeros(1,5);
                        for r = 1:5, t0 = tic; embedStore(H,delta,P); tt(r) = toc(t0); end
                        v.tEmb(end+1) = 1000*median(tt);
                    end
                end
            end
            rows(end+1,:) = {m.label,iters(t),median(v.relMed),median(v.relP99),max(v.relMax), ...
                median(v.mgP99),max(v.mgMax),sum(v.errClean),sum(v.errClean > 0),mean(v.berJ30), ...
                mean(v.berNoise),mean(v.clipPct),mean(v.q8rms),mean(v.psnr),mean(v.wb),mean(v.tEmb), ...
                max(v.boundW),max(v.boundG)}; %#ok<AGROW>
            fprintf('[E3] %-12s T = %d done\n',m.label,iters(t));
        end
    end
    writetable(cell2table(rows,'VariableNames',{'Method','T','RelMismatchMedian_pct', ...
        'RelMismatchP99_pct','RelMismatchMax_pct','MarginUseP99','MarginUseMax','ErroneousBitsClean_total', ...
        'CasesWithCleanErrors','BER_JPEG30','BER_Noise001','PixelsClippedAtEmbedding_pct', ...
        'RMS8bitError_LL_overDelta','PSNR','WorstBlock','tEmbed_ms','BoundActive_pct_max', ...
        'BoundActive_gain05_pct_max'}),fullfile(outDir,'E3_iterations.csv'));
end

%% ======================================================================
%  E4 (R1-8, R2-4): main protocol, all keys, erroneous-bit counts, bit planes, paired CIs
%% ======================================================================
if runE4
    e4M = {'qim','rdm25','rdm50','glob','ln9','ln9f50','ndm8'};
    atk = attackList(50);
    xat = {'offset_0.02','offset_-0.02','ramp_diag_0.8_1.2','vignette_0.7'};
    nA = size(atk,1) + numel(xat);
    names = [atk(:,1); xat(:)];
    PER = {};                                    % per image / key / attack rows (reproducibility package)
    BERimg = struct();
    for im = 1:numel(e4M)
        m = getM(M,e4M{im});  P = m.P;
        delta = getDelta(m,tuneFiles,dataDir,wmRaw,tuneKey,dCache);
        B = nan(nA,numel(testKeys),numel(testFiles));
        for k = 1:numel(testFiles)
            H0 = buildHost(testFiles{k},wmRaw,P,testKeys(1));
            for kk = 1:numel(testKeys)
                H  = setKey(H0,testKeys(kk),P);
                Iw = embedStore(H,delta,P);
                ps = psnr(Iw,H.I);  wb = localPSNR(Iw,H.I,64);
                mp = H.M*H.M*3;
                for a = 1:nA
                    if a <= size(atk,1)
                        rng(100*kk + a);                       % same seeds as watermark_eval.m
                        att = atk{a,2}(Iw);
                    else
                        att = applyAttack(xat{a-size(atk,1)},Iw,0);
                    end
                    if isempty(att), continue; end
                    att = fitSize(att,size(H.I,1),size(H.I,2));
                    [bitsE,We] = extractQIM(att,H,delta,P);
                    err = bitsE ~= H.bits;
                    pl = [mean(err(1:mp)) mean(err(mp+1:2*mp)) mean(err(2*mp+1:3*mp))];
                    B(a,kk,k) = 100*mean(err);
                    PER(end+1,:) = {m.label,delta,stripExt(testFiles{k}),testKeys(kk),names{a},ps,wb, ...
                        sum(err),100*mean(err),100*pl(1),100*pl(2),100*pl(3),min(psnr(We,H.Wq),100), ...
                        ncMetric(H.Wq,We)}; %#ok<AGROW>
                end
            end
            fprintf('[E4] %-16s %2d/%d\n',m.label,k,numel(testFiles));
        end
        BERimg.(m.tag) = B;
    end
    T4 = cell2table(PER,'VariableNames',{'Method','Delta','Image','Key','Attack','PSNR','WorstBlock', ...
        'ErroneousBits','BER_pct','BER_MSB_pct','BER_mid_pct','BER_LSB_pct','LogoPSNR_dB','NC'});
    writetable(T4,fullfile(outDir,'E4_per_image_per_key.csv'));
    % summary: mean BER, zero-error rate, rounded-zero-but-nonzero, planes, logo PSNR
    rows = {};
    for im = 1:numel(e4M)
        lab = labelOf(M,e4M{im});
        for a = 1:nA
            s = strcmp(T4.Method,lab) & strcmp(T4.Attack,names{a});
            if ~any(s), continue; end
            e = T4.ErroneousBits(s);  br = T4.BER_pct(s);
            rows(end+1,:) = {lab,names{a},mean(br),std(br),sum(e == 0),numel(e), ...
                sum(round(br*100) == 0 & e > 0),mean(T4.BER_MSB_pct(s)),mean(T4.BER_mid_pct(s)), ...
                mean(T4.BER_LSB_pct(s)),mean(T4.LogoPSNR_dB(s))}; %#ok<AGROW>
        end
    end
    writetable(cell2table(rows,'VariableNames',{'Method','Attack','BER_mean','BER_std','CasesZeroErrors', ...
        'Cases','CasesRounded000ButNonzero','BER_MSB','BER_mid','BER_LSB','LogoPSNR_mean'}), ...
        fullfile(outDir,'E4_summary.csv'));
    % paired per-image differences (keys averaged inside each image = cluster)
    pairs = {'ln9','qim'; 'ln9','rdm25'; 'ln9','rdm50'; 'ln9','glob'; 'ln9','ndm8'; 'ln9f50','rdm50'};
    rows = {};
    for p = 1:size(pairs,1)
        A1 = BERimg.(pairs{p,1});  A2 = BERimg.(pairs{p,2});
        for a = 1:nA
            d = squeeze(mean(A1(a,:,:),2) - mean(A2(a,:,:),2));
            [mu,lo,hi] = bootCI(d,nBoot);
            rows(end+1,:) = {labelOf(M,pairs{p,1}),labelOf(M,pairs{p,2}),names{a},mu,lo,hi, ...
                sum(d < 0),sum(d > 0),numel(d)}; %#ok<AGROW>
        end
    end
    writetable(cell2table(rows,'VariableNames',{'MethodA','MethodB','Attack','MeanDiff_AminusB','CI95_lo', ...
        'CI95_hi','ImagesAbetter','ImagesBbetter','Images'}),fullfile(outDir,'E4_paired_differences.csv'));
end

%% ======================================================================
%  E5 (R2-2): matched-distortion frontier over all keys
%% ======================================================================
if runE5
    e5M = {'qim','lqim','lqim10','rdm10','rdm25','rdm50','rdm100','glob','ln5','ln9','ln15', ...
           'ln5f50','ln9f50','ln15f50','ndm8','ndm16'};
    atk = attackList(50);
    e5A = {'JPEG Q=30','JPEG2000 CR=20','Gaussian blur 5x5 (sigma 1)','Gaussian noise (var 0.001)', ...
           'Gamma 0.9','Contrast stretch'};
    [~,ia] = ismember(e5A,atk(:,1));
    targets = [35 36 37];
    L5 = {};                                      % long table: method, delta, image, key, psnr, wb, BER x attacks
    TU = {};                                      % tuning set: method, delta, mean worst block
    for im = 1:numel(e5M)
        m = getM(M,e5M{im});  P = m.P;
        for d = 1:numel(m.grid)
            delta = m.grid(d);
            wbT = zeros(numel(tuneFiles),1);
            for k = 1:numel(tuneFiles)
                H = buildHost(tuneFiles{k},wmRaw,P,tuneKey);
                wbT(k) = localPSNR(embedStore(H,delta,P),H.I,64);
            end
            TU(end+1,:) = {m.tag,delta,mean(wbT)}; %#ok<AGROW>
            for k = 1:numel(testFiles)
                H0 = buildHost(testFiles{k},wmRaw,P,testKeys(1));
                for kk = 1:numel(testKeys)
                    H  = setKey(H0,testKeys(kk),P);
                    Iw = embedStore(H,delta,P);
                    ber = nan(1,numel(ia));
                    for a = 1:numel(ia)
                        rng(500 + ia(a) + 1000*(kk-1));   % key 1 = seeds of the published operating curves
                        att = atk{ia(a),2}(Iw);
                        if isempty(att), continue; end
                        att = fitSize(att,size(H.I,1),size(H.I,2));
                        ber(a) = 100*mean(extractQIM(att,H,delta,P) ~= H.bits);
                    end
                    L5(end+1,:) = [{m.tag,delta,stripExt(testFiles{k}),kk,psnr(Iw,H.I),localPSNR(Iw,H.I,64)}, num2cell(ber)]; %#ok<AGROW>
                end
            end
            fprintf('[E5] %-16s delta = %.2f done\n',m.label,delta);
        end
    end
    vn = [{'Mode','Delta','Image','KeyIdx','PSNR','WorstBlock'}, matlab.lang.makeValidName(e5A)];
    T5 = cell2table(L5,'VariableNames',vn);
    TT = cell2table(TU,'VariableNames',{'Mode','Delta','TuneWorstBlockMean'});
    writetable(T5,fullfile(outDir,'E5_operating_points_all_keys.csv'));
    writetable(TT,fullfile(outDir,'E5_tuning_worst_block.csv'));
    [Ragg,Rimg,Rpair,Rfro] = frontierAnalysis(T5,TT,e5M,vn(7:end),targets,numel(testKeys),nBoot,M);
    writetable(Ragg,fullfile(outDir,'E5_frontier_aggregate.csv'));
    writetable(Rimg,fullfile(outDir,'E5_frontier_per_image.csv'));
    writetable(Rpair,fullfile(outDir,'E5_paired_differences.csv'));
    writetable(Rfro,fullfile(outDir,'E5_frozen_tuning_step.csv'));
    plotFrontier(Rimg,M,{'rdm10','rdm25','rdm50','rdm100'},{'ln5','ln9','ln15'},{'ln5f50','ln9f50','ln15f50'}, ...
        {'qim','lqim','lqim10','ndm8','ndm16'},36,outDir);            % rebuilt Fig. 6
end

%% ======================================================================
%  E6 (R2-3): one-factor controls, ramp directions and slopes
%% ======================================================================
if runE6
    e6M = {'ln9','c_one2d_9_mean','c_blk9_mean','c_sym2d_9_rms', ...
           'c_sym1d_11_mean','c_one1d_10_mean','c_sym1d_25_mean','c_one1d_24_mean', ...
           'c_sym1d_51_mean','c_one1d_50_mean','c_sym1d_51_rms','c_one1d_50_rms', ...
           'rdm10','rdm25','rdm50','rdm50nw','rdm25nw','glob'};
    dirs = {'diag','anti','horz','vert'};
    spans = [0.05 0.10 0.20 0.30 0.40];          % ramp from 1-span to 1+span
    e6A = {'JPEG Q=30','Gaussian noise (var 0.001)','Gaussian blur 5x5 (sigma 1)','Gamma 0.9','Contrast stretch'};
    xat = {'offset_0.02','offset_-0.02','vignette_0.7','vignette_0.5'};
    for di = 1:numel(dirs)
        for sp = spans
            xat{end+1} = sprintf('ramp_%s_%.2f_%.2f',dirs{di},1-sp,1+sp); %#ok<SAGROW>
        end
    end
    atk = attackList(50);  [~,ia] = ismember(e6A,atk(:,1));
    names = [e6A(:); xat(:)];  nA = numel(names);
    rows = {};
    for im = 1:numel(e6M)
        m = getM(M,e6M{im});  P = m.P;
        delta = getDelta(m,tuneFiles,dataDir,wmRaw,tuneKey,dCache);
        B = nan(nA,numel(testKeys),numel(testFiles));  ps = [];  wbs = [];
        for k = 1:numel(testFiles)
            H0 = buildHost(testFiles{k},wmRaw,P,testKeys(1));
            for kk = 1:numel(testKeys)
                H  = setKey(H0,testKeys(kk),P);
                Iw = embedStore(H,delta,P);
                ps(end+1) = psnr(Iw,H.I);  wbs(end+1) = localPSNR(Iw,H.I,64); %#ok<SAGROW>
                for a = 1:nA
                    if a <= numel(ia), rng(100*kk + ia(a)); att = atk{ia(a),2}(Iw);
                    else, att = applyAttack(names{a},Iw,0); end
                    att = fitSize(att,size(H.I,1),size(H.I,2));
                    B(a,kk,k) = 100*mean(extractQIM(att,H,delta,P) ~= H.bits);
                end
            end
            fprintf('[E6] %-22s %2d/%d\n',m.label,k,numel(testFiles));
        end
        for a = 1:nA
            v = squeeze(mean(B(a,:,:),2));
            [mu,lo,hi] = bootCI(v,nBoot);
            rows(end+1,:) = {m.label,delta,mean(ps),mean(wbs),names{a},mu,lo,hi}; %#ok<AGROW>
        end
    end
    writetable(cell2table(rows,'VariableNames',{'Method','Delta','PSNR','WorstBlock','Attack','BER_mean', ...
        'CI95_lo','CI95_hi'}),fullfile(outDir,'E6_controls.csv'));
end

%% ======================================================================
%  E7 (R2-1, R2-4): NDM, payload compositions and densities on an independent image set
%% ======================================================================
if runE7 && ~isempty(extraDir)
    xFiles = listImages(extraDir);
    e7M = {'qim','rdm50','glob','ln9','ln9f50','ndm8'};
    pay = {'logo16_R975','logo','16',[9 7 5]; 'rand16_R975','random','16',[9 7 5]; ...
           'logo8_R975','logo','8',[9 7 5]; 'logo16_R531','logo','16',[5 3 1]; ...
           'logo16_R1197','logo','16',[11 9 7]};
    e7A = {'None','JPEG Q=50','JPEG Q=30','Gaussian noise (var 0.001)','Gaussian blur 5x5 (sigma 1)', ...
           'Gain x0.9 (brightness)','Gain x1.1 (brightness)','Gamma 0.9','Contrast stretch', ...
           'Crop 10% area (right/bottom)'};
    xat = {'offset_0.02','ramp_diag_0.8_1.2','vignette_0.7'};
    atk = attackList(50);  [~,ia] = ismember(e7A,atk(:,1));
    names = [e7A(:); xat(:)];  nA = numel(names);
    PER = {};  ST = {};
    for f = 1:numel(xFiles)                           % image statistics (dark / bright smooth area)
        I = loadHost(xFiles{f},defaultP());  LL = llCoeffs(rgb2lum(I),2);
        mu = imfilter(LL,ones(9)/81,'replicate');
        sd = sqrt(max(imfilter(LL.^2,ones(9)/81,'replicate') - mu.^2,0));
        ST(end+1,:) = {stripExt(xFiles{f}),size(I,1),size(I,2),100*mean(mu(:) < 0.5), ...
            100*mean(mu(:) > 3.2 & sd(:)./max(mu(:),1e-3) < 0.03),mean(reshape(rgb2lum(I),[],1))}; %#ok<AGROW>
    end
    writetable(cell2table(ST,'VariableNames',{'Image','Height','Width','PctDark', ...
        'PctBrightSmooth','MeanLuminance'}),fullfile(outDir,'E7_image_statistics.csv'));
    for im = 1:numel(e7M)
        m = getM(M,e7M{im});
        delta = getDelta(m,tuneFiles,dataDir,wmRaw,tuneKey,dCache);
        for pp = 1:size(pay,1)
            P = m.P;  P.Mmax = str2double(pay{pp,3});  P.Rplane = pay{pp,4};  P.payload = pay{pp,2};
            for f = 1:numel(xFiles)
                try
                    H0 = buildHost(xFiles{f},wmRaw,P,testKeys(1));
                catch
                    continue;                          % host too small for this payload
                end
                for kk = 1:numel(testKeys)
                    H  = setKey(H0,testKeys(kk),P);
                    Iw = embedStore(H,delta,P);
                    ps = psnr(Iw,H.I);  wb = localPSNR(Iw,H.I,64);
                    mp = H.M*H.M*3;  dens = 100*mp*sum(P.Rplane)/H.S;
                    for a = 1:nA
                        if a <= numel(ia), rng(100*kk + ia(a)); att = atk{ia(a),2}(Iw);
                        else, att = applyAttack(names{a},Iw,0); end
                        att = fitSize(att,size(H.I,1),size(H.I,2));
                        [bitsE,We] = extractQIM(att,H,delta,P);
                        err = bitsE ~= H.bits;
                        PER(end+1,:) = {m.label,pay{pp,1},stripExt(xFiles{f}),testKeys(kk),H.M,numel(H.bits), ...
                            dens,names{a},ps,wb,sum(err),100*mean(err),100*mean(err(1:mp)), ...
                            100*mean(err(mp+1:2*mp)),100*mean(err(2*mp+1:end)),min(psnr(We,H.Wq),100)}; %#ok<AGROW>
                    end
                end
            end
            fprintf('[E7] %-16s %-14s done\n',m.label,pay{pp,1});
        end
    end
    T7 = cell2table(PER,'VariableNames',{'Method','Payload','Image','Key','M','Bits','DensityPct', ...
        'Attack','PSNR','WorstBlock','ErroneousBits','BER_pct','BER_MSB','BER_mid','BER_LSB','LogoPSNR'});
    writetable(T7,fullfile(outDir,'E7_per_image_per_key.csv'));
    writetable(summariseE7(T7,nBoot),fullfile(outDir,'E7_summary.csv'));
end

%% ======================================================================
%  E8 (R2-5): worst block vs block size / offset, local SSIM, reader-study crops
%% ======================================================================
if runE8
    e8M = {'qim','rdm50','glob','ln9','ln9f50','ndm8'};
    bs  = [32 64 128];
    cropDir = fullfile(outDir,'E8_crops');  if ~exist(cropDir,'dir'), mkdir(cropDir); end
    rows = {};
    crop = struct();
    for im = 1:numel(e8M)
        m = getM(M,e8M{im});  P = m.P;
        delta = getDelta(m,tuneFiles,dataDir,wmRaw,tuneKey,dCache);
        for k = 1:numel(testFiles)
            H0 = buildHost(testFiles{k},wmRaw,P,testKeys(1));
            for kk = 1:numel(testKeys)
                H  = setKey(H0,testKeys(kk),P);
                Iw = embedStore(H,delta,P);
                for b = bs
                    offs = round(b*[0 0.25 0.5 0.75]);
                    wbo = zeros(numel(offs));
                    for i1 = 1:numel(offs)
                        for i2 = 1:numel(offs)
                            wbo(i1,i2) = localPSNRoff(Iw,H.I,b,offs(i1),offs(i2));
                        end
                    end
                    [~,smap] = ssim(rgb2lum(Iw),rgb2lum(H.I));
                    sso = zeros(numel(offs));
                    for i1 = 1:numel(offs)
                        for i2 = 1:numel(offs)
                            sso(i1,i2) = blockMinMean(smap,b,offs(i1),offs(i2));
                        end
                    end
                    rows(end+1,:) = {m.label,stripExt(testFiles{k}),testKeys(kk),b,wbo(1,1),min(wbo(:)), ...
                        max(wbo(:)),sso(1,1),min(sso(:)),max(sso(:))}; %#ok<AGROW>
                end
                if kk == 1                               % crops for an optional reader assessment
                    if strcmp(m.tag,'ln9')
                        [r0,c0] = worstBlockPos(Iw,H.I,64);
                        crop.(sprintf('i%d',k)) = [r0 c0];
                    end
                end
            end
        end
        fprintf('[E8] %-16s done\n',m.label);
    end
    writetable(cell2table(rows,'VariableNames',{'Method','Image','Key','Block','WorstPSNR_offset0', ...
        'WorstPSNR_minOverOffsets','WorstPSNR_maxOverOffsets','WorstSSIM_offset0','WorstSSIM_minOverOffsets', ...
        'WorstSSIM_maxOverOffsets'}),fullfile(outDir,'E8_block_sensitivity.csv'));
    % crops of the LN-QIM worst region (128 x 128 around it) for every method, first key
    for im = 1:numel(e8M)
        m = getM(M,e8M{im});  P = m.P;  delta = getDelta(m,tuneFiles,dataDir,wmRaw,tuneKey,dCache);
        for k = 1:numel(testFiles)
            f = sprintf('i%d',k);  if ~isfield(crop,f), continue; end
            H  = buildHost(testFiles{k},wmRaw,P,testKeys(1));
            Iw = embedStore(H,delta,P);
            rc = crop.(f);  r0 = max(1,min(rc(1)-32,size(Iw,1)-127));  c0 = max(1,min(rc(2)-32,size(Iw,2)-127));
            imwrite(H.I(r0:r0+127,c0:c0+127,:),fullfile(cropDir,sprintf('%s_original.png',stripExt(testFiles{k}))));
            imwrite(Iw(r0:r0+127,c0:c0+127,:),fullfile(cropDir,sprintf('%s_%s.png',stripExt(testFiles{k}),m.tag)));
        end
    end
end
%% ======================================================================
%  E9 (R2-4 follow-up): step chosen per image for a target PSNR. The step is side
%  information shared with the key (one scalar per image), like the host size.
%% ======================================================================
if runE9
    e9M = {'qim','rdm50','glob','ln9','ln9f50','ndm8'};
    e9A = {'None','JPEG Q=50','JPEG Q=30','Gaussian noise (var 0.001)','Gaussian blur 5x5 (sigma 1)', ...
           'Gain x0.9 (brightness)','Gain x1.1 (brightness)','Gamma 0.9','Contrast stretch', ...
           'Crop 10% area (right/bottom)'};
    xat = {'offset_0.02','ramp_diag_0.8_1.2','vignette_0.7'};
    atk = attackList(50);  [~,ia] = ismember(e9A,atk(:,1));
    names = [e9A(:); xat(:)];  nA = numel(names);
    % host list with set and group labels
    fl = {};  setl = {};  grp = {};
    G = containers.Map();
    selFile = fullfile(extraDir,'extra_set_selection.csv');
    if ~isempty(extraDir) && exist(selFile,'file')
        Ts = readtable(selFile,'TextType','char');
        for r = 1:height(Ts), G(stripExt(Ts.File{r})) = Ts.Group{r}; end
    end
    if ~isempty(extraDir)
        xf = listImages(extraDir);
        for f = 1:numel(xf)
            b = stripExt(xf{f});  fl{end+1} = xf{f};  setl{end+1} = 'DIV2K'; %#ok<SAGROW>
            if isKey(G,b), grp{end+1} = G(b); else, grp{end+1} = 'DIV2K'; end %#ok<SAGROW>
        end
    end
    if e9IncludeTest
        for f = 1:numel(testFiles)
            fl{end+1} = testFiles{f};  setl{end+1} = 'Test';  grp{end+1} = 'test'; %#ok<SAGROW>
        end
    end
    PER = {};
    for im = 1:numel(e9M)
        m = getM(M,e9M{im});  P = m.P;
        for f = 1:numel(fl)
            H0 = buildHost(fl{f},wmRaw,P,testKeys(1));
            for kk = 1:numel(testKeys)
                H = setKey(H0,testKeys(kk),P);
                [delta,Iw] = deltaForPSNR(H,P,targetPSNR);
                ps = psnr(Iw,H.I);  wb = localPSNR(Iw,H.I,64);
                mp = H.M*H.M*3;
                for a = 1:nA
                    if a <= numel(ia), rng(100*kk + ia(a)); att = atk{ia(a),2}(Iw);
                    else, att = applyAttack(names{a},Iw,0); end
                    att = fitSize(att,size(H.I,1),size(H.I,2));
                    bitsE = extractQIM(att,H,delta,P);
                    err = bitsE ~= H.bits;
                    PER(end+1,:) = {m.label,setl{f},grp{f},stripExt(fl{f}),testKeys(kk),delta,names{a}, ...
                        ps,wb,sum(err),100*mean(err),100*mean(err(1:mp)),100*mean(err(2*mp+1:end))}; %#ok<AGROW>
                end
            end
            fprintf('[E9] %-16s %-12s %2d/%d\n',m.label,stripExt(fl{f}),f,numel(fl));
        end
    end
    T9 = cell2table(PER,'VariableNames',{'Method','Set','Group','Image','Key','Delta','Attack','PSNR', ...
        'WorstBlock','ErroneousBits','BER_pct','BER_MSB','BER_LSB'});
    writetable(T9,fullfile(outDir,'E9_per_image_per_key.csv'));
    writetable(summariseE9(T9,nBoot),fullfile(outDir,'E9_summary.csv'));
end

fprintf('\nAll requested experiments finished. Results in %s\n',outDir);

%% ======================================================================
%                         METHOD DEFINITIONS
%% ======================================================================
function M = methodList()
    gStd = [0.08 0.10 0.12 0.14 0.16 0.18 0.20 0.21 0.22 0.23 0.24 0.25];
    gExt = [gStd 0.26 0.28 0.30 0.32 0.35];
    gNdm = [0.05 0.08 0.10 0.12 0.15 0.18 0.20 0.22 0.25 0.30 0.35 0.40 0.50 0.60 0.80 1.00];
    M = struct('tag',{},'label',{},'P',{},'delta',{},'grid',{});
    % published methods (selected steps of the first submission, Section 6.1 / Table 1)
    M(end+1) = mk('qim','Plain QIM',struct('method','qim'),0.20,gStd);
    M(end+1) = mk('lqim','LQIM mu=0.346',struct('method','lqim','lqimMu',0.3461),0.20,gExt);
    M(end+1) = mk('lqim10','LQIM mu=10',struct('method','lqim','lqimMu',10),0.21,gExt);
    M(end+1) = mk('rdm10','RDM L=10',struct('method','rdm','rdmL',10),0.21,gExt);
    M(end+1) = mk('rdm25','RDM L=25',struct('method','rdm','rdmL',25),0.22,gExt);
    M(end+1) = mk('rdm50','RDM L=50',struct('method','rdm','rdmL',50),0.21,gExt);
    M(end+1) = mk('rdm100','RDM L=100',struct('method','rdm','rdmL',100),0.21,gExt);
    M(end+1) = mk('glob','Global mean',struct('method','gaininv','normWin',Inf),0.23,gStd);
    M(end+1) = mk('ln5','LN-QIM 5x5',struct('method','gaininv','normWin',5),0.21,gStd);
    M(end+1) = mk('ln9','LN-QIM 9x9',struct('method','gaininv','normWin',9),0.22,gStd);
    M(end+1) = mk('ln15','LN-QIM 15x15',struct('method','gaininv','normWin',15),0.22,gStd);
    M(end+1) = mk('ln9f25','LN-QIM 9x9 f=0.25',struct('method','gaininv','normWin',9,'mFloorFrac',0.25),0.22,gStd);
    M(end+1) = mk('ln5f50','LN-QIM 5x5 f=0.5',struct('method','gaininv','normWin',5,'mFloorFrac',0.5),0.21,gStd);
    M(end+1) = mk('ln9f50','LN-QIM 9x9 f=0.5',struct('method','gaininv','normWin',9,'mFloorFrac',0.5),0.22,gStd);
    M(end+1) = mk('ln15f50','LN-QIM 15x15 f=0.5',struct('method','gaininv','normWin',15,'mFloorFrac',0.5),0.22,gStd);
    % new in the revision: steps selected by the same tuning rule (delta = [])
    M(end+1) = mk('ndm8','NDM 8x8 blocks',struct('method','ndm','ndmB',8),[],gNdm);
    M(end+1) = mk('ndm16','NDM 16x16 blocks',struct('method','ndm','ndmB',16),[],gNdm);
    M(end+1) = mk('rdm25nw','RDM L=25, column restart',struct('method','rdm','rdmL',25,'scanWrap',false),[],gExt);
    M(end+1) = mk('rdm50nw','RDM L=50, column restart',struct('method','rdm','rdmL',50,'scanWrap',false),[],gExt);
    % one-factor controls (fixed-point encoder, replicated borders, no scan wrap)
    M(end+1) = mk('c_one2d_9_mean','One-sided 9x9 mean',ctl(kOne2d(9),'mean'),[],gExt);
    M(end+1) = mk('c_blk9_mean','Block 9x9 mean (not centred)',struct('method','ctrl','ctrlBlock',9,'ctrlStat','mean'),[],gExt);
    M(end+1) = mk('c_sym2d_9_rms','Symmetric 9x9 RMS',ctl(ones(9),'rms'),[],gExt);
    M(end+1) = mk('c_sym1d_11_mean','Symmetric strip 11, mean',ctl(ones(11,1),'mean'),[],gExt);
    M(end+1) = mk('c_one1d_10_mean','One-sided strip 10, mean',ctl(kOne1d(10),'mean'),[],gExt);
    M(end+1) = mk('c_sym1d_25_mean','Symmetric strip 25, mean',ctl(ones(25,1),'mean'),[],gExt);
    M(end+1) = mk('c_one1d_24_mean','One-sided strip 24, mean',ctl(kOne1d(24),'mean'),[],gExt);
    M(end+1) = mk('c_sym1d_51_mean','Symmetric strip 51, mean',ctl(ones(51,1),'mean'),[],gExt);
    M(end+1) = mk('c_one1d_50_mean','One-sided strip 50, mean',ctl(kOne1d(50),'mean'),[],gExt);
    M(end+1) = mk('c_sym1d_51_rms','Symmetric strip 51, RMS',ctl(ones(51,1),'rms'),[],gExt);
    M(end+1) = mk('c_one1d_50_rms','One-sided strip 50, RMS',ctl(kOne1d(50),'rms'),[],gExt);
end

function m = mk(tag,label,ov,delta,grid)
    P = defaultP();  f = fieldnames(ov);
    for i = 1:numel(f), P.(f{i}) = ov.(f{i}); end
    P.gainInvariant = strcmp(P.method,'gaininv');
    m = struct('tag',tag,'label',label,'P',P,'delta',delta,'grid',grid);
end

function s = ctl(K,stat)
    s = struct('method','ctrl','ctrlK',K,'ctrlStat',stat,'ctrlBlock',0);
end

function K = kOne1d(L)
% L previous coefficients of the same LL column (k itself excluded), as RDM, without wrap
    K = zeros(2*L+1,1);  K(1:L) = 1;
end

function K = kOne2d(N)
% N x N window whose last row contains k (k at the centre of the bottom row): same
% footprint as the symmetric N x N window, centroid (N-1)/2 rows above k
    K = zeros(2*N-1,N);  K(1:N,:) = 1;
end

function P = defaultP()
    P = struct('method','qim','level',2,'B',3,'Mmax',16,'Rplane',[9 7 5],'useDither',true, ...
        'gainInvariant',false,'normWin',9,'mFloorFrac',0,'fpIter',4,'rdmL',50,'rdmP',2, ...
        'lqimMu',NaN,'lqimXs',4,'ctrlK',[],'ctrlStat','mean','ctrlBlock',0,'ndmB',8,'ndmS0',0.5, ...
        'payload','logo','scanWrap',true);
end

function m = getM(M,tag)
    i = find(strcmp({M.tag},tag),1);
    if isempty(i), error('Unknown method tag %s',tag); end
    m = M(i);
end

function s = labelOf(M,tag)
    m = getM(M,tag);  s = m.label;
end

function delta = getDelta(m,tuneFiles,dataDir,wmRaw,tuneKey,cacheFile)
% Published methods: step of the first submission. New methods: same rule as
% watermark_eval.m (tuning set, mean PSNR >= 38 dB, lowest mean BER over JPEG 30..100).
    if ~isempty(m.delta), delta = m.delta; return; end
    C = struct();
    if exist(cacheFile,'file'), C = load(cacheFile); end
    if isfield(C,m.tag), delta = C.(m.tag); return; end
    quals = 30:10:100;  nD = numel(m.grid);
    ps = zeros(nD,numel(tuneFiles));  br = zeros(nD,numel(tuneFiles));
    for k = 1:numel(tuneFiles)
        H = buildHost(tuneFiles{k},wmRaw,m.P,tuneKey);
        for d = 1:nD
            Iw = embedStore(H,m.grid(d),m.P);
            ps(d,k) = psnr(Iw,H.I);
            b = zeros(1,numel(quals));
            for q = 1:numel(quals)
                b(q) = mean(extractQIM(jpegAttack(Iw,quals(q)),H,m.grid(d),m.P) ~= H.bits);
            end
            br(d,k) = mean(b);
        end
    end
    mp = mean(ps,2);  mb = mean(br,2);  ok = mp >= 38;
    if ~any(ok), [~,i] = max(mp);
    else, mb(~ok) = Inf;  i = find(mb <= min(mb) + 1e-6,1,'first'); end
    delta = m.grid(i);
    if ok(end), warning('%s: largest delta of the grid meets 38 dB; extend the grid.',m.label); end
    C.(m.tag) = delta;  save(cacheFile,'-struct','C');
    fprintf('[delta] %-28s selected %.3f on the tuning set (mean PSNR %.2f dB)\n',m.label,delta,mp(i));
end

%% ======================================================================
%                     NEW NORMALIZERS (revision)
%% ======================================================================
function m = ctrlNorm(C,P)
% Control normalizers: arbitrary kernel (replicated borders) or non-overlapping
% blocks, statistic 'mean' or 'rms'; same 1e-3 lower bound as LN-QIM
    if P.ctrlBlock > 0
        m = blockStat(C,P.ctrlBlock,P.ctrlStat);
    else
        K = P.ctrlK/sum(P.ctrlK(:));
        if strcmp(P.ctrlStat,'rms')
            m = sqrt(max(imfilter(C.^2,K,'replicate'),0));
        else
            m = imfilter(C,K,'replicate');
        end
    end
    m = max(m,1e-3);
end

function m = blockStat(C,b,stat)
    [h,w] = size(C);  m = zeros(h,w);
    for r0 = 1:b:h
        for c0 = 1:b:w
            rr = r0:min(r0+b-1,h);  cc = c0:min(c0+b-1,w);  v = C(rr,cc);
            if strcmp(stat,'rms'), s = sqrt(mean(v(:).^2)); else, s = mean(v(:)); end
            m(rr,cc) = s;
        end
    end
end

function [z,mb,sb] = ndmFwd(LL,P)
% NDM (Zhu & Ding, EURASIP JASP 2012, Eq. 17-20) applied to non-overlapping
% B x B blocks of the LL band: zero-mean, unit-variance block vector, scaled by
% ndmS0 and shifted to c so that delta keeps a comparable meaning (relabels delta only)
    c = 2^P.level*0.5;  [h,w] = size(LL);  b = P.ndmB;
    mb = zeros(h,w);  sb = ones(h,w);
    for r0 = 1:b:h
        for c0 = 1:b:w
            rr = r0:min(r0+b-1,h);  cc = c0:min(c0+b-1,w);  v = LL(rr,cc);
            mb(rr,cc) = mean(v(:));  sb(rr,cc) = max(std(v(:),1),1e-3);
        end
    end
    z = c + P.ndmS0*(LL(:) - mb(:))./sb(:);
end

function xn = ndmEmbed(LL,b,slotMap,dith,delta,P)
% y = lambda * S_x * Q(x') + eta, lambda and eta of Zhu & Ding Eq. (18)-(19),
% so that every block keeps its sample mean and its sample standard deviation
    [z,mb,sb] = ndmFwd(LL,P);
    zq = qimSlots(z,b,slotMap,dith,delta);
    qe = (zq - z)/P.ndmS0;  xp = (LL(:) - mb(:))./sb(:);
    xn = LL(:);  [h,w] = size(LL);  bs = P.ndmB;
    for r0 = 1:bs:h
        for c0 = 1:bs:w
            rr = r0:min(r0+bs-1,h);  cc = c0:min(c0+bs-1,w);
            [R,Cc] = ndgrid(rr,cc);  id = sub2ind([h w],R(:),Cc(:));
            q = qe(id);  x1 = xp(id);
            lam = (1 + mean((q - mean(q)).^2) + 2*mean(q.*x1))^(-1/2);
            s = sb(id(1));  mu = mb(id(1));
            eta = mu - lam*s*mean(q);
            xn(id) = lam*s*(x1 + q) + eta;
        end
    end
end

function g = rdmNorm2(x,P,nr)
% RDM normalizer with the original column scan (wrap) or restarted in every column
    if P.scanWrap, g = rdmNorm(x,P); return; end
    nc = numel(x)/nr;  g = zeros(size(x(:)));
    for j = 1:nc
        id = (j-1)*nr+1:j*nr;  g(id) = rdmNorm(x(id),P);
    end
end

%% ======================================================================
%                     ANALYSIS HELPERS (revision)
%% ======================================================================
function used = usedSlots(H)
    used = cell2mat(cellfun(@(s) s(:),H.slotMap(:),'UniformOutput',false));
end

function cls = regionClasses(LLh,P)
% 0 mid, 1 flat, 2 textured (terciles of the local coefficient of variation of the
% host LL band in a 9x9 window, interior only), 3 border (within 4 coefficients of
% the band edge), 4 wrap (RDM with column wrap: first L coefficients of a column)
    [nr,nc] = size(LLh);  h = 4;
    [CC,RR] = meshgrid(1:nc,1:nr);
    border = RR <= h | RR > nr-h | CC <= h | CC > nc-h;
    mu = imfilter(LLh,ones(9)/81,'replicate');
    sd = sqrt(max(imfilter(LLh.^2,ones(9)/81,'replicate') - mu.^2,0));
    cv = sd./max(mu,1e-3);
    wrap = false(nr,nc);
    if strcmp(P.method,'rdm') && P.scanWrap, wrap = RR <= P.rdmL; end
    in = ~border & ~wrap;
    t1 = qtile(cv(in),1/3);  t2 = qtile(cv(in),2/3);
    cls = zeros(nr,nc);
    cls(in & cv <= t1) = 1;  cls(in & cv >= t2) = 2;
    cls(border) = 3;  cls(wrap & ~border) = 4;
end

function G = gainField(sz,name)
    tok = strsplit(name,'_');
    switch tok{1}
        case 'ramp',     G = rampMapDir(sz,str2double(tok{3}),str2double(tok{4}),tok{2});
        case 'vignette', G = vignetteMap(sz,str2double(tok{2}));
        otherwise, error('gainField: %s',name);
    end
end

function rel = predictRelShift(LL,G,P)
% First-order relative shift of the normalized coefficient under x_j' = G_j x_j:
%   (z'-z)/z ~ -g' (p_hat_k - p_k) / G_k,
% p_hat_k = centroid of the support weighted by w_kj x_j (mean normalizers) or by
% w_kj x_j^2 (root-mean-square normalizers); this equals -g'd/G - g'r/(G mu) of Eq. (14).
% Positions are true LL positions, so replicated borders (clamped positions) and the
% column-scan wrap of RDM are included. Floored coefficients: rel = G_k - 1.
    s = 2^P.level;  [nr,nc] = size(LL);
    Gll = llCoeffs(G(:,:,1),P.level)/s;              % mean gain over each 4x4 block
    [gc,gr] = gradient(Gll);                         % per LL coefficient (columns, rows)
    [CC,RR] = meshgrid(1:nc,1:nr);
    c = 2^P.level*0.5;
    switch P.method
        case {'gaininv','ctrl'}
            if strcmp(P.method,'gaininv'), stat = 'mean'; else, stat = P.ctrlStat; end
            if strcmp(stat,'rms'), wx = LL.^2; else, wx = LL; end
            if strcmp(P.method,'gaininv') && isinf(P.normWin)
                cR = sum(wx(:).*RR(:))/sum(wx(:))*ones(nr,nc);
                cC = sum(wx(:).*CC(:))/sum(wx(:))*ones(nr,nc);
            elseif strcmp(P.method,'ctrl') && P.ctrlBlock > 0
                cR = blockStat(wx.*RR,P.ctrlBlock,'mean')./blockStat(wx,P.ctrlBlock,'mean');
                cC = blockStat(wx.*CC,P.ctrlBlock,'mean')./blockStat(wx,P.ctrlBlock,'mean');
            else
                if strcmp(P.method,'gaininv'), K = ones(P.normWin); else, K = P.ctrlK; end
                K = K/sum(K(:));
                den = imfilter(wx,K,'replicate');
                cR = imfilter(wx.*RR,K,'replicate')./den;
                cC = imfilter(wx.*CC,K,'replicate')./den;
            end
            relN = (gr.*(cR - RR) + gc.*(cC - CC))./Gll;
            % RMS: g'^2 = sum w G_j^2 x_j^2 -> g'/g ~ G_k (1 + g'(p~ - p_k)/G_k), p~ weighted by x_j^2
            rel = -relN(:);
            if strcmp(P.method,'gaininv') && P.mFloorFrac > 0
                mm = localMean(LL,setfield(P,'mFloorFrac',0)); %#ok<SFLD>
                fl = mm(:) <= P.mFloorFrac*c;
                rel(fl) = Gll(fl) - 1;
            end
        case 'rdm'
            x2 = LL(:).^2;  rv = RR(:);  cv = CC(:);  n = numel(x2);  L = P.rdmL;
            if P.scanWrap, seg = ones(n,1); else, seg = cv; end
            rel = zeros(n,1);
            for sgm = unique(seg)'
                id = find(seg == sgm);
                a0 = [0; cumsum(x2(id))];  aR = [0; cumsum(x2(id).*rv(id))];  aC = [0; cumsum(x2(id).*cv(id))];
                k = (1:numel(id))';  lo = max(1,k-L);  cnt = k - lo;
                s0 = a0(k) - a0(lo);  sR = aR(k) - aR(lo);  sC = aC(k) - aC(lo);
                ok = cnt > 0 & s0 > 0;
                r = Gll(id) - 1;                              % first sample: constant normalizer c
                r(ok) = -(gr(id(ok)).*(sR(ok)./s0(ok) - rv(id(ok))) + ...
                          gc(id(ok)).*(sC(ok)./s0(ok) - cv(id(ok))))./Gll(id(ok));
                rel(id) = r;
            end
        otherwise
            rel = zeros(nr*nc,1);
    end
end

function r = corrSafe(a,b)
    if numel(a) < 3 || std(a) == 0 || std(b) == 0, r = NaN; return; end
    cc = corrcoef(a,b);  r = cc(1,2);
end

function [z,softC] = softCopies(Iatt,H,delta,P)
% Per-copy soft values of Eq. (6); > 0 means closer to the bit-1 lattice
    Iatt = fitSize(toRGB(Iatt),size(H.I,1),size(H.I,2));
    LL = llCoeffs(rgb2lum(Iatt),P.level);
    z  = toQDomain(LL,P);
    softC = cell(1,P.B);
    for p = 1:P.B
        idx = H.slotMap{p};
        xs  = z(idx) - H.dith(idx)*delta;
        q0  = delta*round(xs/delta);
        q1  = delta*round((xs - delta/2)/delta) + delta/2;
        softC{p} = abs(xs-q0) - abs(xs-q1);
    end
end

function [mu,lo,hi] = bootCI(v,nBoot)
% Mean and 95 % percentile bootstrap CI; v holds one value per image (keys already
% averaged inside each image, i.e. images are the resampled clusters)
    v = v(~isnan(v(:)));  n = numel(v);
    if n == 0, mu = NaN; lo = NaN; hi = NaN; return; end
    s = rng;  rng(12345);
    bm = mean(v(randi(n,n,nBoot)),1);
    rng(s);
    mu = mean(v);  lo = qtile(bm,0.025);  hi = qtile(bm,0.975);
end

function [Ragg,Rimg,Rpair,Rfro] = frontierAnalysis(T5,TT,modes,atkVars,targets,nK,nBoot,M)
% (a) test-set aggregate target (the rule of the first submission): mean BER vs mean
%     worst-block PSNR over the delta grid, interpolated at the target, per key;
% (b) per-image target: each image/key curve interpolated at the target, keys averaged
%     inside the image; mean over images with cluster-bootstrap CI;
% (c) paired per-image differences between methods (b) with cluster-bootstrap CI;
% (d) deployable: largest grid delta whose mean TUNING worst block >= target, frozen,
%     evaluated on the test set (no interpolation on test outcomes).
    ra = {};  ri = {};  rp = {};  rf = {};
    imgs = unique(T5.Image);
    store = struct();
    for i = 1:numel(modes)
        t = T5(strcmp(T5.Mode,modes{i}),:);
        lab = labelOf(M,modes{i});
        dl = unique(t.Delta);
        for a = 1:numel(atkVars)
            for tg = targets
                vk = nan(1,nK);
                for kk = 1:nK
                    tk = t(t.KeyIdx == kk,:);
                    mb = arrayfun(@(d) mean(tk.(atkVars{a})(tk.Delta == d),'omitnan'),dl);
                    mw = arrayfun(@(d) mean(tk.WorstBlock(tk.Delta == d)),dl);
                    vk(kk) = interpAt(mw,mb,tg);
                end
                ra(end+1,:) = {lab,atkVars{a},tg,vk(1),mean(vk,'omitnan'),std(vk,'omitnan')}; %#ok<AGROW>
                vi = nan(numel(imgs),1);  nNaN = 0;
                for j = 1:numel(imgs)
                    v = nan(1,nK);
                    for kk = 1:nK
                        tj = t(strcmp(t.Image,imgs{j}) & t.KeyIdx == kk,:);
                        v(kk) = interpAt(tj.WorstBlock,tj.(atkVars{a}),tg);
                    end
                    nNaN = nNaN + sum(isnan(v));
                    vi(j) = mean(v,'omitnan');
                end
                [mu,lo,hi] = bootCI(vi,nBoot);
                ri(end+1,:) = {lab,atkVars{a},tg,mu,lo,hi,nNaN}; %#ok<AGROW>
                store.(sprintf('%s__%s__%d',modes{i},atkVars{a},tg)) = vi;
                tu = TT(strcmp(TT.Mode,modes{i}),:);
                okd = tu.Delta(tu.TuneWorstBlockMean >= tg);
                if isempty(okd), continue; end
                dS = max(okd);
                vf = nan(numel(imgs),1);
                for j = 1:numel(imgs)
                    vf(j) = mean(t.(atkVars{a})(strcmp(t.Image,imgs{j}) & abs(t.Delta - dS) < 1e-9),'omitnan');
                end
                [mu,lo,hi] = bootCI(vf,nBoot);
                wbT = mean(t.WorstBlock(abs(t.Delta - dS) < 1e-9));
                rf(end+1,:) = {lab,atkVars{a},tg,dS,wbT,mu,lo,hi}; %#ok<AGROW>
            end
        end
    end
    pairs = {'ln9','rdm50'; 'ln9','rdm100'; 'ln5','rdm10'; 'ln15','rdm25'; 'ln9f50','rdm50'; ...
             'ln15f50','rdm100'; 'ln9','ndm8'; 'ln9','qim'};
    for p = 1:size(pairs,1)
        if ~all(ismember(pairs(p,:),modes)), continue; end
        for a = 1:numel(atkVars)
            for tg = targets
                d = store.(sprintf('%s__%s__%d',pairs{p,1},atkVars{a},tg)) - ...
                    store.(sprintf('%s__%s__%d',pairs{p,2},atkVars{a},tg));
                [mu,lo,hi] = bootCI(d,nBoot);
                rp(end+1,:) = {labelOf(M,pairs{p,1}),labelOf(M,pairs{p,2}),atkVars{a},tg,mu,lo,hi, ...
                    sum(d < 0),sum(d > 0)}; %#ok<AGROW>
            end
        end
    end
    Ragg  = cell2table(ra,'VariableNames',{'Method','Attack','TargetWB','BER_key1','BER_meanOverKeys','SD_overKeys'});
    Rimg  = cell2table(ri,'VariableNames',{'Method','Attack','TargetWB','BER_mean','CI95_lo','CI95_hi','CurvesNotReachingTarget'});
    Rpair = cell2table(rp,'VariableNames',{'MethodA','MethodB','Attack','TargetWB','MeanDiff','CI95_lo','CI95_hi','ImagesAbetter','ImagesBbetter'});
    Rfro  = cell2table(rf,'VariableNames',{'Method','Attack','TargetWB','DeltaFrozen','TestWorstBlockMean','BER_mean','CI95_lo','CI95_hi'});
end

function plotFrontier(Rimg,M,famR,famL,famF,singles,tg,outDir)
% Rebuilt Fig. 6: gamma 0.9 BER against JPEG Q=30 and blur BER at worst-block PSNR tg,
% per-image targets averaged over keys, 95 % cluster-bootstrap bars on both axes
    xs = matlab.lang.makeValidName({'JPEG Q=30','Gaussian blur 5x5 (sigma 1)'});
    ys = matlab.lang.makeValidName('Gamma 0.9');
    h = figure('Color','w','Position',[50 50 1100 430]);
    fams = {famR,famL,famF};  sty = {'-s','-o','--o'};
    for pnl = 1:2
        subplot(1,2,pnl);  hold on;  grid on;  set(gca,'YScale','log');
        for f = 1:3
            X = [];  Y = [];
            for i = 1:numel(fams{f})
                [x,xl,xh] = getPt(Rimg,labelOf(M,fams{f}{i}),xs{pnl},tg);
                [y,yl,yh] = getPt(Rimg,labelOf(M,fams{f}{i}),ys,tg);
                errorbar(x,y,y-yl,yh-y,x-xl,xh-x,'k','LineStyle','none','HandleVisibility','off');
                text(x,y*1.15,labelOf(M,fams{f}{i}),'FontSize',7);
                X(end+1) = x;  Y(end+1) = y; %#ok<AGROW>
            end
            plot(X,Y,sty{f},'LineWidth',1.2);
        end
        for i = 1:numel(singles)
            [x,xl,xh] = getPt(Rimg,labelOf(M,singles{i}),xs{pnl},tg);
            [y,yl,yh] = getPt(Rimg,labelOf(M,singles{i}),ys,tg);
            if isnan(x) || isnan(y), continue; end
            errorbar(x,y,y-yl,yh-y,x-xl,xh-x,'^','HandleVisibility','off');
            text(x,y*1.15,labelOf(M,singles{i}),'FontSize',7);
        end
        if pnl == 1, xlabel('BER under JPEG Q=30 (%)'); else, xlabel('BER under Gaussian blur 5x5 (%)'); end
        ylabel('BER under gamma 0.9 (%)');  title(char('a'+pnl-1));
    end
    legend({'RDM (L)','LN-QIM (N x N)','LN-QIM + floor 0.5'},'Location','southoutside','Orientation','horizontal');
    try, exportgraphics(h,fullfile(outDir,'Fig6_frontier_all_keys.pdf'),'ContentType','vector');
    catch, saveas(h,fullfile(outDir,'Fig6_frontier_all_keys.png')); end
end

function [v,lo,hi] = getPt(R,lab,atk,tg)
    s = strcmp(R.Method,lab) & strcmp(R.Attack,atk) & R.TargetWB == tg;
    if ~any(s), v = NaN; lo = NaN; hi = NaN; return; end
    v = R.BER_mean(find(s,1));  lo = R.CI95_lo(find(s,1));  hi = R.CI95_hi(find(s,1));
end

function [d,Iw] = deltaForPSNR(H,P,target)
% Bisection on log(delta): largest step whose PSNR (after 8-bit storage) is >= target.
% PSNR decreases with delta; 18 halvings of [0.01, 4] give a relative precision < 0.003 %.
    lo = log(0.01);  hi = log(4);
    Iw = embedStore(H,exp(hi),P);
    if psnr(Iw,H.I) >= target, d = exp(hi); return; end
    for it = 1:18
        mid = (lo + hi)/2;
        if psnr(embedStore(H,exp(mid),P),H.I) >= target, lo = mid; else, hi = mid; end
    end
    d = exp(lo);  Iw = embedStore(H,d,P);
end

function S = summariseE9(T,nBoot)
% Mean BER with 95 % cluster-bootstrap interval (keys averaged inside each image), per
% method, set and group, plus 'all' for each set; mean PSNR, worst block and step range.
    T.Grp2 = T.Group;
    U = T;  U.Grp2 = repmat({'all'},height(U),1);
    A = [T; U];
    meth = unique(A.Method);  sets = unique(A.Set);  atk = unique(A.Attack);
    rows = {};
    for i = 1:numel(meth)
        for st = 1:numel(sets)
            gr = unique(A.Grp2(strcmp(A.Set,sets{st})));
            for g = 1:numel(gr)
                for a = 1:numel(atk)
                    s = strcmp(A.Method,meth{i}) & strcmp(A.Set,sets{st}) & strcmp(A.Grp2,gr{g}) & strcmp(A.Attack,atk{a});
                    if ~any(s), continue; end
                    t = A(s,:);  im = unique(t.Image);  v = zeros(numel(im),1);
                    for j = 1:numel(im), v(j) = mean(t.BER_pct(strcmp(t.Image,im{j}))); end
                    [mu,lo,hi] = bootCI(v,nBoot);
                    rows(end+1,:) = {meth{i},sets{st},gr{g},atk{a},numel(im),mean(t.Delta),min(t.Delta), ...
                        max(t.Delta),mean(t.PSNR),mean(t.WorstBlock),mu,lo,hi,100*mean(t.ErroneousBits == 0)}; %#ok<AGROW>
                end
            end
        end
    end
    S = cell2table(rows,'VariableNames',{'Method','Set','Group','Attack','Images','DeltaMean','DeltaMin', ...
        'DeltaMax','PSNR','WorstBlock','BER_mean','CI95_lo','CI95_hi','PctCasesZeroErrors'});
end

function S = summariseE7(T,nBoot)
    meth = unique(T.Method);  pay = unique(T.Payload);  atk = unique(T.Attack);
    rows = {};
    for i = 1:numel(meth)
        for p = 1:numel(pay)
            for a = 1:numel(atk)
                s = strcmp(T.Method,meth{i}) & strcmp(T.Payload,pay{p}) & strcmp(T.Attack,atk{a});
                if ~any(s), continue; end
                t = T(s,:);  im = unique(t.Image);  v = zeros(numel(im),1);
                for j = 1:numel(im), v(j) = mean(t.BER_pct(strcmp(t.Image,im{j}))); end
                [mu,lo,hi] = bootCI(v,nBoot);
                rows(end+1,:) = {meth{i},pay{p},atk{a},numel(im),mean(t.DensityPct),mean(t.PSNR), ...
                    mean(t.WorstBlock),mu,lo,hi,100*mean(t.ErroneousBits == 0),mean(t.BER_MSB), ...
                    mean(t.BER_mid),mean(t.BER_LSB),mean(t.LogoPSNR)}; %#ok<AGROW>
            end
        end
    end
    S = cell2table(rows,'VariableNames',{'Method','Payload','Attack','Images','DensityPct','PSNR','WorstBlock', ...
        'BER_mean','CI95_lo','CI95_hi','PctCasesZeroErrors','BER_MSB','BER_mid','BER_LSB','LogoPSNR'});
end

function v = localPSNRoff(A,B,b,or,oc)
% Worst b x b block PSNR with the block grid shifted by (or, oc) pixels
    [h,w,~] = size(A);  v = Inf;
    for r = 1+or:b:h-b+1
        for c = 1+oc:b:w-b+1
            e = A(r:r+b-1,c:c+b-1,:) - B(r:r+b-1,c:c+b-1,:);
            mse = mean(e(:).^2);
            if mse > 0, v = min(v,10*log10(1/mse)); end
        end
    end
    if isinf(v), v = 100; end
end

function v = blockMinMean(smap,b,or,oc)
% Lowest block mean of an SSIM map on a b x b grid shifted by (or, oc)
    [h,w] = size(smap);  v = Inf;
    for r = 1+or:b:h-b+1
        for c = 1+oc:b:w-b+1
            blk = smap(r:r+b-1,c:c+b-1);  v = min(v,mean(blk(:)));
        end
    end
end

function [r0,c0] = worstBlockPos(A,B,b)
    [h,w,~] = size(A);  best = Inf;  r0 = 1;  c0 = 1;
    for r = 1:b:h-b+1
        for c = 1:b:w-b+1
            e = A(r:r+b-1,c:c+b-1,:) - B(r:r+b-1,c:c+b-1,:);
            p = -10*log10(max(mean(e(:).^2),1e-12));
            if p < best, best = p; r0 = r; c0 = c; end
        end
    end
end

function [Iw,info,If,preClip] = embedStore2(H,delta,P)
% embedStore with the float image before 8-bit storage and the fraction of pixel
% values that the embedding pushed outside [0,1] (clipped)
    [If,info] = embedQIM(H.I,H.bitsEmb,H.slotMap,H.dith,delta,P);
    preClip = info.preClip;
    Iw = im2double(im2uint8(If));
end

function files = resolveFiles(d,names)
    files = cell(size(names));
    for i = 1:numel(names)
        f = dir(fullfile(d,[names{i} '.*']));
        if isempty(f), error('Image %s not found in %s',names{i},d); end
        files{i} = fullfile(d,f(1).name);
    end
end

function files = listImages(d)
    ex = {'*.png','*.tif','*.tiff','*.bmp','*.ppm','*.PNG','*.TIF','*.TIFF','*.BMP','*.PPM'};
    files = {};
    for e = 1:numel(ex)
        f = dir(fullfile(d,ex{e}));
        files = [files, fullfile(d,{f.name})]; %#ok<AGROW>
    end
    files = unique(files);
end

function s = stripExt(f)
    [~,s] = fileparts(f);
end

function [A,AU] = applyAttack(name,X,seed) %#ok<INUSD>
% Deterministic valumetric attacks with their unclipped version (for clipping masks).
% Names: gain_<g>, offset_<b>, ramp_<dir>_<g0>_<g1>, vignette_<gc>, gamma0.9
    AU = [];
    if strcmp(name,'gamma0.9'), A = X.^0.9; return; end
    tok = strsplit(name,'_');
    switch tok{1}
        case 'gain',     AU = X*str2double(tok{2});
        case 'offset',   AU = X + str2double(tok{2});
        case 'ramp',     AU = X.*rampMapDir(size(X),str2double(tok{3}),str2double(tok{4}),tok{2});
        case 'vignette', AU = X.*vignetteMap(size(X),str2double(tok{2}));
        otherwise, error('Unknown attack %s',name);
    end
    A = min(max(AU,0),1);
end

function G = rampMapDir(sz,g0,g1,dirn)
% Gain growing linearly from g0 to g1 in normalized image coordinates.
% diag: top-left -> bottom-right (as in the first submission); anti: bottom-left ->
% top-right; horz: left -> right; vert: top -> bottom. For an H x W image the gain
% increments per pixel are (g1-g0)/(2(H-1)) vertically and (g1-g0)/(2(W-1))
% horizontally for 'diag'/'anti', (g1-g0)/(W-1) for 'horz', (g1-g0)/(H-1) for 'vert'.
    [c,r] = meshgrid(1:sz(2),1:sz(1));
    u = (r-1)/(sz(1)-1);  v = (c-1)/(sz(2)-1);
    switch dirn
        case 'diag', t = (u + v)/2;
        case 'anti', t = ((1-u) + v)/2;
        case 'horz', t = v;
        case 'vert', t = u;
        otherwise, error('ramp direction %s',dirn);
    end
    G = g0 + (g1-g0)*t;
    if numel(sz) == 3, G = repmat(G,1,1,sz(3)); end
end

function G = vignetteMap(sz,gc)
% Radial quadratic fall-off (copied from extra_attacks.m): gain 1 at the centre
% ((H+1)/2, (W+1)/2), gc in the four corners; coordinates normalized per axis
    [c,r] = meshgrid(1:sz(2),1:sz(1));
    u  = (r-(sz(1)+1)/2)/((sz(1)-1)/2);   v = (c-(sz(2)+1)/2)/((sz(2)-1)/2);
    rr = sqrt(u.^2 + v.^2)/sqrt(2);
    G  = 1 - (1-gc)*rr.^2;
    if numel(sz) == 3, G = repmat(G,1,1,sz(3)); end
end

%% ======================================================================
%      CORE FUNCTIONS (verbatim from watermark_eval.m v6 unless marked NEW)
%% ======================================================================
function I = loadHost(file,P)
    I   = toRGB(im2double(imread(file)));
    blk = max(8,2^P.level);
    hh  = blk*floor(size(I,1)/blk);  ww = blk*floor(size(I,2)/blk);
    I   = I(1:hh,1:ww,:);
end

function H = buildHost(file,wmRaw,P,key)
    I   = loadHost(file,P);
    S   = (size(I,1)/2^P.level)*(size(I,2)/2^P.level);
    M   = min(P.Mmax, floor(sqrt(S/(3*sum(P.Rplane)))));
    if M < 4, error('Host image %s is too small.',file); end
    Wref = min(max(imresize(wmRaw,[M M]),0),1);
    bits = bitsFromWM(Wref,P.B);
    if strcmp(P.payload,'random')                     % NEW: key-independent random payload
        s = rng;  rng(777);  bits = rand(numel(bits),1) > 0.5;  rng(s);
    end
    H = struct('I',I,'M',M,'S',S,'Wref',Wref,'bits',bits,'file',file);
    H.Wq = wmFromBits(bits,M,P.B);
    H = setKey(H,key,P);
end

function H = setKey(H,key,P)
    [H.slotMap,H.pn,H.dith] = makeSlotsUEP(H.S,numel(H.bits),P.B,P.Rplane,key,P.useDither);
    H.bitsEmb = xor(H.bits,H.pn);
    H.key = key;
end

function [Iw,info] = embedStore(H,delta,P)
    [Iw,info] = embedQIM(H.I,H.bitsEmb,H.slotMap,H.dith,delta,P);
    Iw = im2double(im2uint8(Iw));
end

function I = toRGB(I)
    if size(I,3)==1, I = repmat(I,1,1,3); end
    if size(I,3)>3,  I = I(:,:,1:3);      end
end

function Y = rgb2lum(I)
    Y = 0.299*I(:,:,1) + 0.587*I(:,:,2) + 0.114*I(:,:,3);
end

function C = llCoeffs(Y,level)
    s = 2^level;  [h,w] = size(Y);
    C = reshape(sum(sum(reshape(Y,s,h/s,s,w/s),1),3),h/s,w/s)/s;
end

function m = localMean(C,P)
    mid      = 2^P.level*0.5;
    floorVal = max(1e-3, P.mFloorFrac*mid);
    if isinf(P.normWin)
        m = max(mean(C(:))*ones(size(C)),floorVal);
    else
        m = max(imfilter(C,ones(P.normWin)/P.normWin^2,'replicate'),floorVal);
    end
end

function g = rdmNorm(y,P)
    y  = y(:);  n = numel(y);  c = 2^P.level*0.5;
    cs = [0; cumsum(abs(y).^P.rdmP)];
    k  = (1:n)';  a = max(1,k-P.rdmL);  cnt = k - a;
    s  = cs(k) - cs(a);
    g  = c*ones(n,1);
    v  = cnt > 0;
    g(v) = (s(v)./cnt(v)).^(1/P.rdmP);
    g  = max(g,1e-3);
end

function y = rdmEmbed(x,bitSlot,dith,delta,P)
    n = numel(x);  L = P.rdmL;  p = P.rdmP;  c = 2^P.level*0.5;
    y = x(:);  ap = zeros(n,1);  run = 0;
    for k = 1:n
        cnt = min(k-1,L);
        if cnt == 0, g = c; else, g = max((run/cnt)^(1/p),1e-3); end
        if ~isnan(bitSlot(k))
            z    = c*x(k)/g;
            off  = dith(k)*delta + bitSlot(k)*delta/2;
            y(k) = (delta*round((z-off)/delta) + off)*g/c;
        end
        ap(k) = abs(y(k))^p;  run = run + ap(k);
        if k > L, run = run - ap(k-L); end
    end
end

function sb = slotBits(S,b,slotMap)
    sb = nan(S,1);  B = numel(slotMap);  mp = numel(b)/B;
    for p = 1:B
        bp = b((p-1)*mp+1:p*mp);
        for r = 1:size(slotMap{p},2), sb(slotMap{p}(:,r)) = bp; end
    end
end

function s = lqimScale(P)
    c = 2^P.level*0.5;
    s = P.lqimXs*(1 + P.lqimMu*c/P.lqimXs)*log1p(P.lqimMu)/P.lqimMu;
end

function u = lqimFwd(x,P)
    u = lqimScale(P)*log1p(P.lqimMu*abs(x)/P.lqimXs)/log1p(P.lqimMu);
end

function x = lqimInv(u,P)
    x = P.lqimXs/P.lqimMu*expm1(u/lqimScale(P)*log1p(P.lqimMu));
end

function bits = bitsFromWM(W,B)
    Wq   = uint8(min(max(round(W*(2^B-1)),0),2^B-1));
    bits = false(size(W,1),size(W,2),3,B);
    for p = 1:B
        bits(:,:,:,p) = logical(bitget(Wq,B-p+1));
    end
    bits = bits(:);
end

function W = wmFromBits(bits,M,B)
    bits = reshape(double(bits),M,M,3,B);
    Wq = zeros(M,M,3);
    for p = 1:B
        Wq = Wq + bits(:,:,:,p)*2^(B-p);
    end
    W = Wq/(2^B-1);
end

function [slotMap,pn,dith] = makeSlotsUEP(S,m,B,Rplane,key,useDither)
    mp = m/B;
    if numel(Rplane) ~= B, error('Rplane must have exactly B = %d entries.',B); end
    need = mp*sum(Rplane);
    if need > S, error('Payload needs %d slots but only %d are available.',need,S); end
    s = rng;  rng(key);
    perm = randperm(S);
    pn   = rand(m,1) > 0.5;
    if useDither, dith = rand(S,1); else, dith = zeros(S,1); end
    rng(s);
    slotMap = cell(1,B);  pos = 0;
    for p = 1:B
        slotMap{p} = reshape(perm(pos+1:pos+mp*Rplane(p)),mp,Rplane(p));
        pos = pos + mp*Rplane(p);
    end
end

function zn = qimSlots(z,b,slotMap,dith,delta)
    zn = z;
    B  = numel(slotMap);  mp = numel(b)/B;
    for p = 1:B
        bp = b((p-1)*mp+1 : p*mp);
        for r = 1:size(slotMap{p},2)
            idx = slotMap{p}(:,r);
            off = dith(idx)*delta + bp*delta/2;
            zn(idx) = delta*round((z(idx) - off)/delta) + off;
        end
    end
end

function [Iw,info] = embedQIM(I,bits,slotMap,dith,delta,P)
    Y  = rgb2lum(I);
    LL = llCoeffs(Y,P.level);
    x  = LL(:);
    b  = double(bits(:));
    c  = 2^P.level*0.5;
    info = struct('m',[],'xn',[],'size',size(LL),'preClip',NaN);
    switch P.method
        case 'qim'
            xn = qimSlots(x,b,slotMap,dith,delta);
        case 'gaininv'
            xn = x;
            for it = 1:P.fpIter
                m  = localMean(reshape(xn,size(LL)),P);  m = m(:);
                xn = qimSlots(x.*c./m,b,slotMap,dith,delta).*m./c;
            end
            info.m = m;
        case 'ctrl'                                          % NEW: control normalizers, same fixed point
            xn = x;
            for it = 1:P.fpIter
                m  = ctrlNorm(reshape(xn,size(LL)),P);  m = m(:);
                xn = qimSlots(x.*c./m,b,slotMap,dith,delta).*m./c;
            end
            info.m = m;
        case 'rdm'
            if P.scanWrap
                xn = rdmEmbed(x,slotBits(numel(x),b,slotMap),dith,delta,P);
            else                                             % NEW: scan restarted in every column
                sbAll = slotBits(numel(x),b,slotMap);  nr = size(LL,1);  xn = x;
                for j = 1:size(LL,2)
                    id = (j-1)*nr+1:j*nr;
                    xn(id) = rdmEmbed(x(id),sbAll(id),dith(id),delta,P);
                end
            end
        case 'lqim'
            xn = lqimInv(qimSlots(lqimFwd(x,P),b,slotMap,dith,delta),P);
        case 'ndm'                                           % NEW: NDM on LL blocks
            xn = ndmEmbed(LL,b,slotMap,dith,delta,P);
        otherwise
            error('Unknown method "%s".',P.method);
    end
    info.xn = xn;
    s  = 2^P.level;
    dY = kron(reshape(xn - x,size(LL)),ones(s))/s;
    Iw = I + repmat(dY,1,1,3);
    info.preClip = mean(Iw(:) < 0 | Iw(:) > 1);              % NEW: reporting only
    Iw = min(max(Iw,0),1);
end

function z = toQDomain(LL,P)
    c = 2^P.level*0.5;
    switch P.method
        case 'gaininv'
            m = localMean(LL,P);  z = c*LL(:)./m(:);
        case 'ctrl'                                          % NEW
            m = ctrlNorm(LL,P);   z = c*LL(:)./m(:);
        case 'rdm'
            x = LL(:);  z = c*x./rdmNorm2(x,P,size(LL,1));   % identical to rdmNorm when scanWrap
        case 'lqim'
            z = lqimFwd(LL(:),P);
        case 'ndm'                                           % NEW
            z = ndmFwd(LL,P);
        otherwise
            z = LL(:);
    end
end

function [bits,We] = extractQIM(Iatt,H,delta,P)
    Iatt = fitSize(toRGB(Iatt),size(H.I,1),size(H.I,2));
    LL = llCoeffs(rgb2lum(Iatt),P.level);
    x  = toQDomain(LL,P);
    mp = H.M*H.M*3;
    bitsv = false(mp*P.B,1);
    for p = 1:P.B
        soft = zeros(mp,1);
        for r = 1:size(H.slotMap{p},2)
            idx = H.slotMap{p}(:,r);
            xs  = x(idx) - H.dith(idx)*delta;
            q0  = delta*round(xs/delta);
            q1  = delta*round((xs - delta/2)/delta) + delta/2;
            soft = soft + (abs(xs-q0) - abs(xs-q1));
        end
        bitsv((p-1)*mp+1 : p*mp) = soft > 0;
    end
    bits = xor(bitsv,H.pn);
    We   = wmFromBits(bits,H.M,P.B);
end

function A = fitSize(A,h,w)
    A = A(1:min(end,h),1:min(end,w),:);
    if size(A,1) < h || size(A,2) < w
        A(h,w,end) = 0;
    end
end

function v = ncMetric(W,We)
    a = W(:)-mean(W(:));  b = We(:)-mean(We(:));
    d = sqrt(sum(a.^2))*sqrt(sum(b.^2));
    if d==0, v = 0; else, v = sum(a.*b)/d; end
end

function q = qtile(v,p)
    v = sort(v(~isnan(v)));
    if isempty(v), q = NaN; return; end
    pos = 1 + (numel(v)-1)*p;
    lo = floor(pos);  hi = ceil(pos);
    q = v(lo) + (pos-lo)*(v(hi)-v(lo));
end

function y0 = interpAt(x,y,x0)
    x = x(:);  y = y(:);  ok = ~isnan(x) & ~isnan(y);
    x = x(ok);  y = y(ok);
    [x,o] = sort(x);  y = y(o);
    [x,u] = unique(x);  y = y(u);
    if numel(x) < 2 || x0 < x(1) || x0 > x(end), y0 = NaN; return; end
    y0 = interp1(x,y,x0,'linear');
end

function [pmin,p05] = localPSNR(A,B,b)
    [h,w,~] = size(A);  nb = floor(h/b)*floor(w/b);  v = zeros(nb,1);  k = 0;
    for r = 1:b:h-b+1
        for c = 1:b:w-b+1
            k = k + 1;
            e = A(r:r+b-1,c:c+b-1,:) - B(r:r+b-1,c:c+b-1,:);
            mse = mean(e(:).^2);
            if mse == 0, v(k) = 100; else, v(k) = 10*log10(1/mse); end
        end
    end
    v = v(1:k);
    pmin = min(v);
    p05  = qtile(v,0.05);
end

%% ---------------------------- Attacks (verbatim) ----------------------------------
function atk = attackList(demoQ)
    atk = { ...
        'None',                             @(X) X; ...
        'JPEG Q=90',                        @(X) jpegAttack(X,90); ...
        'JPEG Q=70',                        @(X) jpegAttack(X,70); ...
        sprintf('JPEG Q=%d',demoQ),         @(X) jpegAttack(X,demoQ); ...
        'JPEG Q=30',                        @(X) jpegAttack(X,30); ...
        'JPEG2000 CR=20',                   @(X) jp2Attack(X,20); ...
        'Gaussian noise (var 0.001)',       @(X) imnoise(X,'gaussian',0,0.001); ...
        'Salt & pepper (d=0.01)',           @(X) imnoise(X,'salt & pepper',0.01); ...
        'Median 3x3',                       @medianAttack; ...
        'Gaussian blur 5x5 (sigma 1)',      @(X) imfilter(X,fspecial('gaussian',5,1),'replicate'); ...
        'Sharpening',                       @(X) min(max(imsharpen(X),0),1); ...
        'JPEG Q=70 + noise (var 0.0005)',   @(X) imnoise(jpegAttack(X,70),'gaussian',0,0.0005); ...
        'Gain x0.9 (brightness)',           @(X) min(max(0.9*X,0),1); ...
        'Gain x1.1 (brightness)',           @(X) min(max(1.1*X,0),1); ...
        'Gamma 0.9',                        @(X) X.^0.9; ...
        'Contrast stretch',                 @(X) imadjust(X,stretchlim(X),[]); ...
        'Histogram equalization',           @histeqAttack; ...
        'Scaling 0.5 (rescaled to orig.)',  @resizeAttack; ...
        'Center block 10% zeroed',          @blockZeroAttack; ...
        'Crop 10% area (right/bottom)',     @cropAlignedAttack; ...
        'Crop 4 px top-left (desync)',      @cropDesyncAttack; ...
        'Rotation 1 deg (no inverse)',      @rotateAttack};
    [~,ia] = unique(atk(:,1),'stable');
    atk = atk(ia,:);
end

function A = jpegAttack(I,Q)
    tmp = [tempname '.jpg'];
    imwrite(I,tmp,'Quality',Q);
    A = im2double(imread(tmp));
    delete(tmp);
end

function A = jp2Attack(I,cr)
    tmp = [tempname '.jp2'];
    try
        imwrite(im2uint8(I),tmp,'CompressionRatio',cr);
        A = im2double(imread(tmp));
    catch
        A = [];
    end
    if exist(tmp,'file'), delete(tmp); end
end

function A = medianAttack(I)
    A = I;
    for c = 1:3, A(:,:,c) = medfilt2(I(:,:,c),[3 3]); end
end

function A = histeqAttack(I)
    A = I;
    for c = 1:3, A(:,:,c) = histeq(I(:,:,c)); end
end

function A = resizeAttack(I)
    A = imresize(imresize(I,0.5),[size(I,1) size(I,2)]);
    A = min(max(A,0),1);
end

function A = blockZeroAttack(I)
    A = I;
    [h,w,~] = size(I);
    ch = round(sqrt(0.10)*h);  cw = round(sqrt(0.10)*w);
    r0 = round((h-ch)/2)+1;    c0 = round((w-cw)/2)+1;
    A(r0:r0+ch-1,c0:c0+cw-1,:) = 0;
end

function A = cropAlignedAttack(I)
    [h,w,~] = size(I);
    A = I(1:round(sqrt(0.9)*h),1:round(sqrt(0.9)*w),:);
end

function A = cropDesyncAttack(I)
    A = I(5:end,5:end,:);
end

function A = rotateAttack(I)
    A = min(max(imrotate(I,1,'bilinear','crop'),0),1);
end
