%% ======================================================================
%  BLIND color image watermarking - evaluation protocol for publication
%  Haar LL(level) of luminance + (dithered) QIM + key-based UEP redundancy
%  Methods: plain QIM (baseline), gain-invariant QIM (proposed, local-mean
%  normalized), RDM (causal, Perez-Gonzalez et al. 2005) and LQIM (mu-law,
%  Kalantari & Ahadi 2010), all in the same LL band with the same payload,
%  slot allocation, dither, repetition and soft decoder.
%
%  Version 6 changes
%   - method switch: 'qim' | 'gaininv' | 'rdm' | 'lqim' (replaces gainInvariant)
%   - RDM: causal l_p norm of the L previous WATERMARKED coefficients (column
%     scan of the LL band); identical rule at the decoder, no iterations needed
%   - LQIM: mu-law companding with Xs = largest LL value (blind); mu chosen on
%     the tuning set by the LQIM watermark-power criterion, then frozen
%   - Valumetric sweeps on the test set: gain 0.5..1.5, gamma 0.6..1.5 and
%     gain followed by JPEG (composite)
%   - Operating curves: BER vs global PSNR and vs worst-64x64-block PSNR for
%     every delta of the grid (test set, first test key; reporting only)
%   - Fixed-point study (gaininv): local-mean mismatch encoder/decoder and BER
%     vs number of iterations, with and without 8-bit storage
%   - The main attack loop, its seeds and the delta grids of 'qim'/'gaininv'
%     are unchanged, so the published tables of v5 are reproduced exactly
%
%  HOW TO RUN (same images and watermark for every run), then compare_results.m:
%     1) method = 'qim';                                   -> results_baseline
%     2) method = 'gaininv'; mFloorFrac = 0;               -> results_gaininv
%     3) method = 'gaininv'; mFloorFrac = 0.5;             -> results_gaininv_f0.50
%     4) method = 'gaininv'; mFloorFrac = 0.25;            -> results_gaininv_f0.25
%     5) method = 'rdm';     rdmL = 50;                    -> results_rdm_L50
%     6) method = 'rdm';     rdmL = 10;                    -> results_rdm_L10
%     7) method = 'lqim';    lqimMu = [];                  -> results_lqim
%  Optional ablation of the window: method = 'gaininv', normWin = 5 or 15
%  (folder gets the suffix _w5 / _w15). normWin = Inf normalizes by the GLOBAL
%  mean of the LL band (one gain estimate per image) -> folder suffix _wInf.
%  Extra valumetric attacks (offset, gain ramp, vignetting) on finished runs:
%  extra_attacks.m (no re-run needed).
%
%  Version 5: local PSNR on 64x64 blocks (worst block, 5th percentile), number
%  of images below the PSNR floor, fixed data folder and watermark.
%  Version 4: per-subset results, finer delta grid, mFloorFrac, zoom figure.
%  Version 3: NC vs quantized reference, nearest-neighbour display, typical /
%  worst image figures, gain-invariant option.
%  Version 2: tuning/test split, keys, extended attacks, dither, timing.
%
%  Requires: Image Processing Toolbox, MATLAB R2018a+ (groupsummary)
%% ======================================================================
clc; clear; close all;

%% ================== 0. Parameters ==================
% >>> SET THESE TWO PATHS ONCE (use the same ones for every run) <<<
dataDir    = '';                       % folder of host images ('' -> folder picker)
wmPathFile = fullfile(pwd,'wm_letters_16x16.png');   % watermark used in all runs

method     = 'qim';                    % 'qim' | 'gaininv' | 'rdm' | 'lqim'
% --- gain-invariant QIM (proposed) ---
normWin    = 9;                        % local-mean window in the LL band (normWin x normWin); Inf = global mean
mFloorFrac = 0;                        % floor on the local mean, fraction of mid-gray (0 = off)
fpIter     = 4;                        % fixed-point iterations of the encoder (>= 1; 1 = no correction)
% --- RDM (Perez-Gonzalez et al., IEEE TSP 2005) ---
rdmL       = 50;                       % number of previous coefficients in the norm
rdmP       = 2;                        % order of the norm (l_p)
% --- LQIM (Kalantari & Ahadi, IEEE TIP 2010) ---
lqimMu     = [];                       % [] -> chosen on the tuning set (power criterion); or a fixed value

level = 2;                             % DWT level: 2 (more capacity) or 3 (more robust per bit)
if level == 2
    delta_values = [0.08 0.10 0.12 0.14 0.16 0.18 0.20 0.21 0.22 0.23 0.24 0.25];
    if any(strcmp(method,{'rdm','lqim'}))      % comparison methods: grid extended upwards so
        delta_values = [delta_values 0.26 0.28 0.30 0.32 0.35];   % the 38 dB point is bracketed
    end
else
    delta_values = [0.15 0.20 0.25 0.28 0.30 0.32 0.35 0.40];
end
delta_values = sort(delta_values);     % ascending -> ties resolved toward the smallest delta
jpeg_values  = 30:10:100;
B         = 3;                         % bit-planes per color channel of the watermark
Mmax      = 16;                        % watermark side (M x M x 3)
Rplane    = [9 7 5];                   % copies per bit-plane [MSB mid LSB]
useDither = true;                      % key-dependent dither
tuneFrac  = 0.3;                       % fraction of images used ONLY to select delta
splitSeed = 1;                         % seed of the tuning / test split
tuneKey   = 999;                       % key used during tuning (never used for testing)
testKeys  = [2024 3031 4047];          % independent keys for the test evaluation
nWrongKeys = 20;                       % wrong keys tried in the security test
demoQ     = 50;                        % JPEG quality shown in the example figures
minPSNR   = 38;                        % imperceptibility floor (dB)
survivableBER = 20;                    % attacks with mean BER below this (%) rank typical/worst images
fullSweepOnTest = true;                % also report the delta x JPEG grid on the test set (reporting only)
showBERSurface  = false;               % 3D surface duplicates the 2D curves; off by default
maxImages = Inf;                       % limit the number of images for a quick run
localBlk  = 64;                        % block size of the local PSNR (worst-region imperceptibility)

% --- additional experiments (v6) ---
runValSweep  = true;                   % gain / gamma / gain+JPEG sweeps on the test set
gainSweep    = 0.50:0.05:1.50;
gammaSweep   = 0.60:0.05:1.50;
compQ        = 70;                     % JPEG quality applied after the gain in the composite sweep
runOpCurve   = true;                   % BER vs PSNR (global and worst block) for every delta
opAttacks    = {'JPEG Q=30','JPEG2000 CR=20','Gaussian blur 5x5 (sigma 1)', ...
                'Gaussian noise (var 0.001)','Gain x0.9 (brightness)','Gamma 0.9'};
runConvStudy = true;                   % fixed-point study (gaininv only)
convIters    = 1:8;

switch method
    case 'qim'
        modeTag = 'baseline';
    case 'gaininv'
        modeTag = 'gaininv';
        if mFloorFrac > 0, modeTag = sprintf('%s_f%.2f',modeTag,mFloorFrac); end
        if normWin ~= 9,   modeTag = sprintf('%s_w%d',modeTag,normWin);      end
        if fpIter ~= 4,    modeTag = sprintf('%s_it%d',modeTag,fpIter);      end
    case 'rdm'
        modeTag = sprintf('rdm_L%d',rdmL);
        if rdmP ~= 2, modeTag = sprintf('%s_p%g',modeTag,rdmP); end
    case 'lqim'
        modeTag = 'lqim';
        if ~isempty(lqimMu), modeTag = sprintf('lqim_mu%g',lqimMu); end
    otherwise
        error('Unknown method "%s".',method);
end
if fpIter < 1, error('fpIter must be >= 1.'); end
gainInvariant = strcmp(method,'gaininv');          % kept for compatibility with older scripts
outDir  = fullfile(pwd,['results_' modeTag]);
modeTex = strrep(modeTag,'_','\_');                % for figure titles (TeX interpreter)

P = struct('method',method,'level',level,'B',B,'Mmax',Mmax,'Rplane',Rplane,'useDither',useDither, ...
           'gainInvariant',gainInvariant,'normWin',normWin,'mFloorFrac',mFloorFrac,'fpIter',fpIter, ...
           'rdmL',rdmL,'rdmP',rdmP,'lqimMu',NaN,'lqimXs',2^level);

%% ================== 1. Dataset, watermark, split ==================
if isempty(dataDir)
    dataDir = uigetdir(pwd,'Select the folder of host images');
    if isequal(dataDir,0), return; end
end
if ~isempty(wmPathFile) && ~exist(wmPathFile,'file')
    warning('Watermark %s not found; please select it.',wmPathFile);
    wmPathFile = '';
end
if isempty(wmPathFile)
    [f,p] = uigetfile({'*.jpg;*.png;*.bmp;*.tif','Images'},'Select color watermark');
    if isequal(f,0), return; end
    wmPathFile = fullfile(p,f);
end
if ~exist(outDir,'dir'), mkdir(outDir); end

exts  = {'*.png','*.jpg','*.jpeg','*.bmp','*.tif','*.tiff','*.pgm','*.ppm'};
exts  = [exts, upper(exts)];
files = {};
for e = 1:numel(exts)
    d = dir(fullfile(dataDir,exts{e}));
    files = [files, {d.name}]; %#ok<AGROW>
end
files = unique(files);
files = files(1:min(numel(files),maxImages));
nFiles = numel(files);
if nFiles == 0, error('No images found in %s',dataDir); end

wmRaw = toRGB(im2double(imread(wmPathFile)));
if size(wmRaw,1) ~= Mmax || size(wmRaw,2) ~= Mmax
    warning(['Watermark is %dx%d but Mmax = %d: it will be resized (interpolation blurs it). ' ...
             'Use a watermark drawn at %dx%d.'],size(wmRaw,1),size(wmRaw,2),Mmax,Mmax,Mmax);
end

rng(splitSeed);
order = randperm(nFiles);
if nFiles >= 2
    nTune   = min(nFiles-1, max(1, round(tuneFrac*nFiles)));
    tuneIdx = order(1:nTune);
    testIdx = order(nTune+1:end);
else
    warning('Only one image: tuning and test sets overlap (NOT valid for publication).');
    tuneIdx = 1;  testIdx = 1;
end
tuneFiles = files(tuneIdx);
testFiles = files(testIdx);
fprintf('Mode: %s | dataset: %d images | tuning: %d | test: %d | test keys: %s\n', ...
    modeTag,nFiles,numel(tuneFiles),numel(testFiles),mat2str(testKeys));

%% ================== 1b. LQIM: mu from the tuning set only ==================
if strcmp(method,'lqim')
    if isempty(lqimMu)
        [Ex,Ex2] = llMoments(tuneFiles,dataDir,P);
        Xs  = P.lqimXs;
        % watermark power of LQIM as a function of mu (restated in Liu et al., Entropy 2018,
        % Eq. 16, from Kalantari & Ahadi 2010); minimized over log10(mu)
        fmu = @(lm) (1 + 2*Ex*Xs./(Ex2*10.^lm) + Xs^2./(Ex2*10.^(2*lm))).*log1p(10.^lm).^2;
        lm  = fminbnd(fmu,-2,4);
        P.lqimMu = 10^lm;
        fprintf('LQIM: E[x] = %.4f, E[x^2] = %.4f on the tuning set -> mu = %.4f (Xs = %g)\n', ...
            Ex,Ex2,P.lqimMu,Xs);
    else
        P.lqimMu = lqimMu;
        fprintf('LQIM: fixed mu = %g (Xs = %g)\n',P.lqimMu,P.lqimXs);
    end
end

%% ================== 2. Delta selection on the TUNING set only ==================
Rtune = sweepDeltaJPEG(tuneFiles,dataDir,wmRaw,P,tuneKey,delta_values,jpeg_values,'tuning');
meanPSNRt = mean(Rtune.psnr,2);
meanBERt  = mean(mean(Rtune.BER,3),2);
meanNCt   = mean(mean(Rtune.NC,3),2);
valid     = meanPSNRt >= minPSNR;
if any(valid)
    berV = meanBERt;  berV(~valid) = Inf;
    ib = find(berV <= min(berV) + 1e-6, 1, 'first');
    if valid(end)
        warning(['The largest delta of the grid (%.2f) still meets the %d dB floor: ' ...
                 'extend delta_values upwards, otherwise this method is compared below its 38 dB point.'], ...
                 delta_values(end),minPSNR);
    end
else
    [~,ib] = max(meanPSNRt);
    warning('No delta reaches minPSNR = %d dB; using the highest-PSNR delta.',minPSNR);
end
bestDelta = delta_values(ib);

tuneTable = table(delta_values(:),meanPSNRt,meanNCt,100*meanBERt,valid, ...
    'VariableNames',{'Delta','PSNR_img','NC_avg','BER_avg_pct','Meets_PSNR_floor'});
fprintf('\n===== Delta selection (tuning set only) =====\n');
disp(tuneTable);
fprintf('Selected delta (frozen for testing) = %.3f\n',bestDelta);
writetable(tuneTable,fullfile(outDir,'tuning_delta_selection.csv'));

%% ================== 3. Full delta x JPEG grid on the TEST set (reporting) ==================
if fullSweepOnTest
    Rtest = sweepDeltaJPEG(testFiles,dataDir,wmRaw,P,testKeys(1),delta_values,jpeg_values,'test grid');
else
    Rtest = [];
end

%% ================== 4. Multi-attack evaluation on TEST images x TEST keys ==================
attacks = attackList(demoQ);
nAtk  = size(attacks,1);
nTest = numel(testFiles);
nK    = numel(testKeys);
nRows = nTest*nK*nAtk;

imgCol = cell(nRows,1);  atkCol = cell(nRows,1);  keyCol = zeros(nRows,1);  subCol = cell(nRows,1);
mPSNR = nan(nRows,1); mSSIM = nan(nRows,1); mBER = nan(nRows,1);
mNC   = nan(nRows,1); mWPSNR = nan(nRows,1); mWSSIM = nan(nRows,1);
eImg = cell(nTest*nK,1); eKey = zeros(nTest*nK,1);  eSub = cell(nTest*nK,1);  eRate = zeros(nTest*nK,1);
ePSNR = zeros(nTest*nK,1); eSSIM = zeros(nTest*nK,1);
eLmin = zeros(nTest*nK,1); eL05  = zeros(nTest*nK,1);   % local PSNR: worst block, 5th percentile
tEmb = zeros(nTest*nK,1);  tExt = zeros(nTest*nK,1);

r = 0;  q = 0;
for k = 1:nTest
    H0 = buildHost(fullfile(dataDir,testFiles{k}),wmRaw,P,testKeys(1));
    szK   = size(H0.I);                                      % subset = host resolution, orientation-free
    subK  = sprintf('%dx%d',max(szK(1:2)),min(szK(1:2)));    % (portrait 512x768 = landscape 768x512)
    rateK = H0.M*H0.M*3*sum(P.Rplane)/H0.S;                  % fraction of LL coefficients modified
    for kk = 1:nK
        H = setKey(H0,testKeys(kk),P);
        t0 = tic;  Iw = embedStore(H,bestDelta,P);  te = toc(t0);
        t0 = tic;  extractQIM(Iw,H,bestDelta,P);    tx = toc(t0);
        q = q + 1;
        eImg{q} = testFiles{k};  eKey(q) = testKeys(kk);  eSub{q} = subK;  eRate(q) = rateK;
        ePSNR(q) = psnr(Iw,H.I); eSSIM(q) = ssimY(Iw,H.I);
        [eLmin(q),eL05(q)] = localPSNR(Iw,H.I,localBlk);
        tEmb(q) = te;  tExt(q) = tx;
        for a = 1:nAtk
            r = r + 1;
            imgCol{r} = testFiles{k};  keyCol(r) = testKeys(kk);  atkCol{r} = attacks{a,1};  subCol{r} = subK;
            rng(100*kk + a);                          % reproducible random attacks
            att = attacks{a,2}(Iw);
            if isempty(att), continue; end            % attack unavailable on this system
            att = fitSize(att,size(H.I,1),size(H.I,2));
            [bitsE,We] = extractQIM(att,H,bestDelta,P);
            mPSNR(r)  = psnr(att,H.I);
            mSSIM(r)  = ssimY(att,H.I);
            mBER(r)   = mean(bitsE ~= H.bits);
            mNC(r)    = ncMetric(H.Wq,We);
            mWPSNR(r) = min(psnr(We,H.Wq),100);       % 100 dB = identical watermark
            mWSSIM(r) = ssimWM(We,H.Wq);
        end
    end
    fprintf('[attacks] %d/%d  %s\n',k,nTest,testFiles{k});
end

T = table(imgCol,subCol,keyCol,atkCol,mPSNR,mSSIM,100*mBER,mNC,mWPSNR,mWSSIM, ...
    'VariableNames',{'Image','Subset','Key','Attack','PSNR_img','SSIM_Y','BER_pct','NC','PSNR_wm','SSIM_wm'});
writetable(T,fullfile(outDir,'test_results_per_image.csv'));

S = groupsummary(T,'Attack',{'mean','std'},{'PSNR_img','BER_pct','NC','PSNR_wm','SSIM_wm'});
[~,ord] = ismember(attacks(:,1),S.Attack);
S = S(ord,:);
berMat = reshape(100*mBER,nAtk,nK,nTest);            % [attack x key x image]
S.median_BER_pct = zeros(nAtk,1);  S.q25_BER_pct = zeros(nAtk,1);  S.q75_BER_pct = zeros(nAtk,1);
for a = 1:nAtk
    v = berMat(a,:,:);
    S.median_BER_pct(a) = qtile(v(:),0.50);
    S.q25_BER_pct(a)    = qtile(v(:),0.25);
    S.q75_BER_pct(a)    = qtile(v(:),0.75);
end
writetable(S,fullfile(outDir,'test_results_summary.csv'));

E = table(eImg,eSub,eKey,100*eRate,ePSNR,eLmin,eL05,eSSIM,tEmb,tExt, ...
    'VariableNames',{'Image','Subset','Key','ModifiedCoeffs_pct','PSNR','PSNR_localMin','PSNR_local5pct', ...
                     'SSIM_Y','tEmbed_s','tExtract_s'});
writetable(E,fullfile(outDir,'test_imperceptibility.csv'));

% ---- Per-subset results (subsets = host resolutions, i.e. different payload ratios) ----
subsets = unique(E.Subset,'stable');
nSub    = numel(subsets);
SS = groupsummary(T,{'Subset','Attack'},{'mean','std'},{'BER_pct','NC'});
writetable(SS,fullfile(outDir,'test_results_summary_by_subset.csv'));
Psub = groupsummary(E,'Subset',{'mean','std','min','max'}, ...
    {'PSNR','PSNR_localMin','PSNR_local5pct','SSIM_Y','ModifiedCoeffs_pct'});
writetable(Psub,fullfile(outDir,'test_imperceptibility_by_subset.csv'));
subMu = nan(nAtk,nSub);  subSd = nan(nAtk,nSub);  subN = zeros(1,nSub);
for s = 1:nSub
    subN(s) = numel(unique(E.Image(strcmp(E.Subset,subsets{s}))));
    for a = 1:nAtk
        row = strcmp(SS.Subset,subsets{s}) & strcmp(SS.Attack,attacks{a,1});
        if any(row), subMu(a,s) = SS.mean_BER_pct(row);  subSd(a,s) = SS.std_BER_pct(row); end
    end
end

fprintf('\n===== TEST results (%s): delta = %.3f, %d images x %d keys =====\n', ...
    modeTag,bestDelta,nTest,nK);
fprintf('Imperceptibility : PSNR = %.2f +/- %.2f dB (min %.2f, max %.2f) | SSIM_Y = %.4f +/- %.4f\n', ...
    mean(ePSNR),std(ePSNR),min(ePSNR),max(ePSNR),mean(eSSIM),std(eSSIM));
fprintf('Local PSNR (%dx%d blocks) : worst block = %.2f +/- %.2f dB (min %.2f) | 5th pct = %.2f +/- %.2f dB\n', ...
    localBlk,localBlk,mean(eLmin),std(eLmin),min(eLmin),mean(eL05),std(eL05));
fprintf('Images below the %d dB floor: global PSNR %d of %d | worst local block %d of %d\n', ...
    minPSNR,numel(unique(eImg(ePSNR<minPSNR))),nTest,numel(unique(eImg(eLmin<minPSNR))),nTest);
fprintf('Timing         : embed %.3f s | extract %.3f s (mean per image)\n',mean(tEmb),mean(tExt));
fprintf('%-34s %18s %8s %18s %16s\n','Attack','BER mean+/-std (%)','median','NC','PSNR_img (dB)');
for a = 1:nAtk
    fprintf('%-34s %8.2f +/- %6.2f %8.2f %8.4f +/- %6.4f %7.2f +/- %5.2f\n',S.Attack{a}, ...
        S.mean_BER_pct(a),S.std_BER_pct(a),S.median_BER_pct(a),S.mean_NC(a),S.std_NC(a), ...
        S.mean_PSNR_img(a),S.std_PSNR_img(a));
end

fprintf('\n----- Per subset (host resolution) -----\n');
for s = 1:nSub
    e = E(strcmp(E.Subset,subsets{s}),:);
    fprintf('%-10s : %2d images | modified LL coeffs %5.1f %% | PSNR = %.2f +/- %.2f dB (min %.2f) | worst local %.2f dB | SSIM_Y = %.4f\n', ...
        subsets{s},subN(s),mean(e.ModifiedCoeffs_pct),mean(e.PSNR),std(e.PSNR),min(e.PSNR),mean(e.PSNR_localMin),mean(e.SSIM_Y));
end
fprintf('%-34s','BER mean (%)');  fprintf('%14s',subsets{:});  fprintf('\n');
for a = 1:nAtk
    fprintf('%-34s',attacks{a,1});  fprintf('%14.2f',subMu(a,:));  fprintf('\n');
end

%% ================== 4b. Valumetric sweeps on the TEST set (v6) ==================
VS = [];
if runValSweep
    nG = numel(gainSweep);  nGm = numel(gammaSweep);  nC = nTest*nK;
    VS = struct('gain',gainSweep,'gamma',gammaSweep,'compQ',compQ, ...
        'berGain',nan(nG,nC),'berGamma',nan(nGm,nC),'berGainJPEG',nan(nG,nC));
    q = 0;
    for k = 1:nTest
        H0 = buildHost(fullfile(dataDir,testFiles{k}),wmRaw,P,testKeys(1));
        for kk = 1:nK
            H  = setKey(H0,testKeys(kk),P);
            Iw = embedStore(H,bestDelta,P);
            q  = q + 1;
            for i = 1:nG
                A = min(max(gainSweep(i)*Iw,0),1);
                VS.berGain(i,q)     = 100*mean(extractQIM(A,H,bestDelta,P) ~= H.bits);
                VS.berGainJPEG(i,q) = 100*mean(extractQIM(jpegAttack(A,compQ),H,bestDelta,P) ~= H.bits);
            end
            for i = 1:nGm
                VS.berGamma(i,q) = 100*mean(extractQIM(Iw.^gammaSweep(i),H,bestDelta,P) ~= H.bits);
            end
        end
        fprintf('[valumetric sweep] %d/%d  %s\n',k,nTest,testFiles{k});
    end
    typ = [repmat({'gain'},nG,1); repmat({'gamma'},nGm,1); repmat({sprintf('gain+JPEG%d',compQ)},nG,1)];
    fac = [gainSweep(:); gammaSweep(:); gainSweep(:)];
    M   = [VS.berGain; VS.berGamma; VS.berGainJPEG];
    med = zeros(size(M,1),1);
    for i = 1:size(M,1), med(i) = qtile(M(i,:),0.5); end
    VST = table(typ,fac,mean(M,2),std(M,0,2),med,max(M,[],2), ...
        'VariableNames',{'Type','Factor','BER_mean_pct','BER_std_pct','BER_median_pct','BER_max_pct'});
    writetable(VST,fullfile(outDir,'valumetric_sweep.csv'));
    fprintf('Valumetric sweep written to valumetric_sweep.csv\n');
end

%% ================== 4c. Operating curves: BER vs PSNR for every delta (v6) ==================
OC = [];
if runOpCurve
    OC = opCurve(testFiles,dataDir,wmRaw,P,testKeys(1),delta_values,attacks,opAttacks,localBlk);
    OC.bestDelta = bestDelta;
    nOA = numel(OC.attacks);
    ocT = table(delta_values(:),mean(OC.psnr,2),mean(OC.localMin,2),'VariableNames',{'Delta','PSNR','PSNR_localMin'});
    for a = 1:nOA
        ocT.(matlab.lang.makeValidName(['BER_' OC.attacks{a}])) = squeeze(mean(OC.BER(:,a,:),3,'omitnan'));
    end
    writetable(ocT,fullfile(outDir,'operating_curves.csv'));
    fprintf('Operating curves written to operating_curves.csv\n');
end

%% ================== 4d. Fixed-point study (gaininv only, v6) ==================
CV = [];
if runConvStudy && strcmp(method,'gaininv')
    CV = convStudy(testFiles,dataDir,wmRaw,P,testKeys(1),bestDelta,convIters);
    cvT = table(convIters(:),mean(CV.relAlgMed,2),mean(CV.relAlgP99,2),mean(CV.relStoMed,2), ...
        mean(CV.relStoP99,2),mean(CV.marginP99,2),mean(CV.berNone,2),mean(CV.berJ50,2),mean(CV.berJ30,2), ...
        mean(CV.psnr,2),'VariableNames',{'Iterations','RelMismatch_alg_median','RelMismatch_alg_p99', ...
        'RelMismatch_stored_median','RelMismatch_stored_p99','MarginUsed_p99','BER_none_pct', ...
        'BER_JPEG50_pct','BER_JPEG30_pct','PSNR'});
    writetable(cvT,fullfile(outDir,'fixed_point_study.csv'));
    fprintf('\n===== Fixed-point study (delta = %.3f) =====\n',bestDelta);  disp(cvT);
end

%% ================== 5. Typical and worst test images (no cherry-picking) ==================
survive = S.mean_BER_pct < survivableBER;            % attacks the scheme is meant to survive
perImg  = squeeze(mean(berMat(survive,1,:),1,'omitnan'));   % first test key
perImg  = perImg(:);
[~,iTyp] = min(abs(perImg - median(perImg)));
[~,iWst] = max(perImg);
fprintf('\nTypical test image: %s (mean BER %.2f %% over %d survivable attacks)\n', ...
    testFiles{iTyp},perImg(iTyp),nnz(survive));
fprintf('Worst   test image: %s (mean BER %.2f %%)\n',testFiles{iWst},perImg(iWst));
Dt = runDemo(fullfile(dataDir,testFiles{iTyp}),wmRaw,P,testKeys(1),bestDelta,attacks);
Dw = runDemo(fullfile(dataDir,testFiles{iWst}),wmRaw,P,testKeys(1),bestDelta,attacks);

% Security test: extraction with many WRONG keys must fail (BER ~ 50 %)
wrongKeys = 1e6 + (1:nWrongKeys);
berWrong  = zeros(nWrongKeys,1);
for w = 1:nWrongKeys
    Hw = setKey(Dt.H,wrongKeys(w),P);
    berWrong(w) = mean(extractQIM(Dt.Iw,Hw,bestDelta,P) ~= Dt.H.bits);
end
fprintf('Wrong-key extraction (%d keys): BER = %.2f +/- %.2f %% (expected ~50 %%)\n', ...
    nWrongKeys,100*mean(berWrong),100*std(berWrong));

%% ================== 6. Figures ==================
aJ = find(strcmp(attacks(:,1),sprintf('JPEG Q=%d',demoQ)),1);
ttl = sprintf('Blind QIM in LL%d (%s, copies %s, \\Delta = %.3f)',level,modeTex,mat2str(Rplane),bestDelta);

% (a) before / after embedding / after compression + watermark: typical and worst image
plotExample(Dt,wmRaw,aJ,demoQ,[ttl ' - typical test image'],fullfile(outDir,'Example_typical.png'));
plotExample(Dw,wmRaw,aJ,demoQ,[ttl ' - worst test image'],  fullfile(outDir,'Example_worst.png'));

% (b) robustness curves (test grid if available, otherwise tuning grid)
if ~isempty(Rtest), Rplot = Rtest; tagPlot = 'test set'; else, Rplot = Rtune; tagPlot = 'tuning set'; end
plotIdx = find(ismember(round(100*delta_values),round(100*[0.08 0.12 0.16 0.20 0.25])) | (1:numel(delta_values)) == ib);
cols    = lines(numel(plotIdx));
figRob = figure('Name','Robustness curves','NumberTitle','off','Color','w','Position',[100 100 1000 420]);
berMean = 100*mean(Rplot.BER,3);  ncMean = mean(Rplot.NC,3);
subplot(1,2,1); hold on; grid on;
for j = 1:numel(plotIdx)
    i = plotIdx(j);
    plot(jpeg_values,berMean(i,:),'-o','Color',cols(j,:),'LineWidth',1+1.5*(i==ib), ...
        'DisplayName',sprintf('\\Delta = %.2f%s',delta_values(i),repmat(' (selected)',1,i==ib)));
end
xlabel('JPEG quality'); ylabel('BER (%)'); ylim([0 max(5,ceil(max(max(berMean(plotIdx,:)))))]);
title(sprintf('BER vs JPEG quality (%s)',tagPlot)); legend('Location','northeast');
subplot(1,2,2); hold on; grid on;
for j = 1:numel(plotIdx)
    i = plotIdx(j);
    plot(jpeg_values,ncMean(i,:),'-o','Color',cols(j,:),'LineWidth',1+1.5*(i==ib), ...
        'DisplayName',sprintf('\\Delta = %.2f%s',delta_values(i),repmat(' (selected)',1,i==ib)));
end
xlabel('JPEG quality'); ylabel('NC'); title(sprintf('NC vs JPEG quality (%s)',tagPlot)); ylim([0 1.02]); legend('Location','southeast');
saveFig(figRob,fullfile(outDir,'Robustness_curves.png'));

% (c) imperceptibility / robustness trade-off (tuning vs test)
figTrade = figure('Name','Trade-off','NumberTitle','off','Color','w');
yyaxis left;  plot(delta_values,meanPSNRt,'-o','LineWidth',1.5,'DisplayName','PSNR (tuning)'); hold on;
if ~isempty(Rtest), plot(delta_values,mean(Rtest.psnr,2),'--o','LineWidth',1.5,'DisplayName','PSNR (test)'); end
ylabel('PSNR (dB)');
yyaxis right; plot(delta_values,100*meanBERt,'-s','LineWidth',1.5,'DisplayName','BER (tuning)'); hold on;
if ~isempty(Rtest), plot(delta_values,100*mean(mean(Rtest.BER,3),2),'--s','LineWidth',1.5,'DisplayName','BER (test)'); end
ylabel('Mean BER over JPEG qualities (%)');
xlabel('\Delta'); grid on; legend('Location','north'); title('Imperceptibility vs robustness');
saveFig(figTrade,fullfile(outDir,'Tradeoff_delta.png'));

% (d) optional BER 3D surface
if showBERSurface
    [X,Y] = meshgrid(jpeg_values,delta_values);
    surfPlot(X,Y,100*mean(Rplot.BER,3),'BER (%)',fullfile(outDir,'BER_Surface.png'));
end

% (e) BER per attack: mean bars, error bars clipped to [0,100], median markers
figBar = figure('Name','BER per attack','NumberTitle','off','Color','w','Position',[100 100 1200 540]);
mu = S.mean_BER_pct;  sd = S.std_BER_pct;  sd(isnan(sd)) = 0;
bar(mu,'FaceColor',[0.30 0.50 0.75],'DisplayName','Mean'); hold on; grid on;
errorbar(1:nAtk,mu,min(sd,mu),min(sd,100-mu),'k.','LineWidth',1,'DisplayName','\pm std (clipped to [0,100])');
plot(1:nAtk,S.median_BER_pct,'rd','MarkerFaceColor','r','MarkerSize',5,'DisplayName','Median');
set(gca,'XTick',1:nAtk,'XTickLabel',S.Attack,'XTickLabelRotation',40);
ylim([0 min(100,max(10,ceil(max(mu+sd)/10)*10))]);
ylabel('BER (%)'); legend('Location','northwest');
title(sprintf('BER under attacks (%s, %d test images x %d keys)',modeTex,nTest,nK));
saveFig(figBar,fullfile(outDir,'BER_per_attack.png'));

% (e2) BER per attack and per subset (host resolution = payload ratio)
if nSub > 1
    figSub = figure('Name','BER per subset','NumberTitle','off','Color','w','Position',[100 100 1250 540]);
    hb = bar(subMu,'grouped');  hold on;  grid on;
    sdS = subSd;  sdS(isnan(sdS)) = 0;
    for s = 1:nSub
        try, x = hb(s).XEndPoints; catch, gw = min(0.8,nSub/(nSub+1.5)); x = (1:nAtk)-gw/2+(2*s-1)*gw/(2*nSub); end
        errorbar(x,subMu(:,s),min(sdS(:,s),subMu(:,s)),min(sdS(:,s),100-subMu(:,s)),'k.','HandleVisibility','off');
    end
    set(gca,'XTick',1:nAtk,'XTickLabel',attacks(:,1),'XTickLabelRotation',40);
    ylim([0 100]);  ylabel('BER (%)');
    legLab = cell(1,nSub);
    for s = 1:nSub
        e = E(strcmp(E.Subset,subsets{s}),:);
        legLab{s} = sprintf('%s (%d images, %.0f%% coeffs modified, PSNR %.2f dB)', ...
            subsets{s},subN(s),mean(e.ModifiedCoeffs_pct),mean(e.PSNR));
    end
    legend(legLab,'Location','northwest');
    title(sprintf('BER under attacks per host resolution (%s)',modeTex));
    saveFig(figSub,fullfile(outDir,'BER_per_attack_by_subset.png'));
end

% (e3) zoom on the smoothest region of the typical image (where embedding is most visible)
plotZoom(Dt,fullfile(outDir,'Zoom_smooth_region_typical.png'));

% (f) extracted watermarks under all attacks: typical and worst image
plotExtracted(Dt,attacks,sprintf('Typical test image: %s',Dt.name),fullfile(outDir,'Extracted_watermarks_typical.png'));
plotExtracted(Dw,attacks,sprintf('Worst test image: %s',Dw.name),  fullfile(outDir,'Extracted_watermarks_worst.png'));

% (g) valumetric sweeps of this mode
if ~isempty(VS)
    figVS = figure('Name','Valumetric sweep','NumberTitle','off','Color','w','Position',[80 80 1300 380]);
    cfg = {VS.gain,VS.berGain,'Gain g';  VS.gamma,VS.berGamma,'\gamma'; ...
           VS.gain,VS.berGainJPEG,sprintf('Gain g, then JPEG Q=%d',compQ)};
    for s = 1:3
        subplot(1,3,s); hold on; grid on;
        m_ = mean(cfg{s,2},2);  sd_ = std(cfg{s,2},0,2);
        fill([cfg{s,1} fliplr(cfg{s,1})],[min(m_+sd_,100)' fliplr(max(m_-sd_,0)')],[0.8 0.85 0.95], ...
            'EdgeColor','none','HandleVisibility','off');
        plot(cfg{s,1},m_,'-o','LineWidth',1.5,'Color',[0.2 0.4 0.7]);
        plot(cfg{s,1},50*ones(size(cfg{s,1})),'k--','HandleVisibility','off');
        xlabel(cfg{s,3}); ylabel('BER (%)'); ylim([0 100]);
    end
    try, sgtitle(sprintf('Valumetric sweeps (%s, \\Delta = %.3f, mean \\pm std)',modeTex,bestDelta)); catch, end
    saveFig(figVS,fullfile(outDir,'Valumetric_sweep.png'));
end

% (h) fixed-point study
if ~isempty(CV)
    figCV = figure('Name','Fixed point','NumberTitle','off','Color','w','Position',[80 80 1000 380]);
    subplot(1,2,1);
    semilogy(convIters,mean(CV.relAlgP99,2),'-o',convIters,mean(CV.relStoP99,2),'-s', ...
             convIters,mean(CV.relStoMed,2),'-d','LineWidth',1.5); grid on;
    xlabel('Encoder iterations'); ylabel('|m_{enc} - m_{dec}| / m_{dec}');
    legend('99th pct, before 8-bit storage','99th pct, stored image','median, stored image','Location','northeast');
    subplot(1,2,2);
    plot(convIters,mean(CV.berJ30,2),'-o',convIters,mean(CV.berJ50,2),'-s',convIters,mean(CV.berNone,2),'-d','LineWidth',1.5);
    grid on; xlabel('Encoder iterations'); ylabel('BER (%)'); legend('JPEG Q=30','JPEG Q=50','No attack');
    try, sgtitle(sprintf('Fixed-point iterations (%s, \\Delta = %.3f)',modeTex,bestDelta)); catch, end
    saveFig(figCV,fullfile(outDir,'Fixed_point_study.png'));
end

%% ================== 7. Save outputs ==================
imwrite(Dt.H.I,fullfile(outDir,'example_original.png'));
imwrite(Dt.Iw,fullfile(outDir,'example_watermarked.png'));
imwrite(Dt.H.Wq,fullfile(outDir,'example_watermark_reference.png'));
imwrite(upWM(Dt.H.Wq),fullfile(outDir,'example_watermark_reference_x.png'));
imwrite(upWM(Dt.We{aJ}),fullfile(outDir,'example_extracted_jpeg_x.png'));

config = struct('mode',modeTag,'method',method,'gainInvariant',gainInvariant,'normWin',normWin, ...
    'mFloorFrac',mFloorFrac,'fpIter',fpIter,'rdmL',rdmL,'rdmP',rdmP,'lqimMu',P.lqimMu,'lqimXs',P.lqimXs, ...
    'localBlk',localBlk,'level',level, ...
    'delta_values',delta_values,'jpeg_values',jpeg_values,'B',B,'Mmax',Mmax,'Rplane',Rplane, ...
    'useDither',useDither,'tuneFrac',tuneFrac,'splitSeed',splitSeed,'tuneKey',tuneKey, ...
    'testKeys',testKeys,'minPSNR',minPSNR,'bestDelta',bestDelta, ...
    'typicalImage',testFiles{iTyp},'worstImage',testFiles{iWst}, ...
    'tuneFiles',{tuneFiles},'testFiles',{testFiles},'dataDir',dataDir,'wmFile',wmPathFile);
save(fullfile(outDir,'watermark_results.mat'),'config','Rtune','Rtest','T','S','E', ...
    'tuneTable','berWrong','VS','OC','CV');
fprintf('\nDone. All tables, figures and the MAT file are in: %s\n',outDir);

%% ======================================================================
%                          LOCAL FUNCTIONS
%% ======================================================================
function R = sweepDeltaJPEG(files,dataDir,wmRaw,P,key,deltas,quals,tag)
% delta x JPEG grid: imperceptibility (no attack) and robustness (JPEG)
    nI = numel(files);  nD = numel(deltas);  nQ = numel(quals);
    R.psnr = zeros(nD,nI);  R.ssim = zeros(nD,nI);
    R.BER  = zeros(nD,nQ,nI);  R.NC = zeros(nD,nQ,nI);
    for k = 1:nI
        H = buildHost(fullfile(dataDir,files{k}),wmRaw,P,key);
        for i = 1:nD
            Iw = embedStore(H,deltas(i),P);
            R.psnr(i,k) = psnr(Iw,H.I);
            R.ssim(i,k) = ssimY(Iw,H.I);
            for j = 1:nQ
                [bitsE,We] = extractQIM(jpegAttack(Iw,quals(j)),H,deltas(i),P);
                R.BER(i,j,k) = mean(bitsE ~= H.bits);
                R.NC(i,j,k)  = ncMetric(H.Wq,We);
            end
        end
        fprintf('[%s] %d/%d  %s\n',tag,k,nI,files{k});
    end
end

function OC = opCurve(files,dataDir,wmRaw,P,key,deltas,attacks,names,blk)
% For every delta: global PSNR, worst-block PSNR and BER under selected attacks.
% Test set, first test key; used only for reporting (delta is still chosen on the tuning set).
    [tf,ia] = ismember(names,attacks(:,1));
    if any(~tf), warning('opAttacks not found in the attack list: %s',strjoin(names(~tf),', ')); end
    ia = ia(tf);  names = names(tf);
    nI = numel(files);  nD = numel(deltas);  nA = numel(ia);
    OC = struct('deltas',deltas,'attacks',{names},'psnr',nan(nD,nI),'localMin',nan(nD,nI), ...
                'BER',nan(nD,nA,nI));
    for k = 1:nI
        H = buildHost(fullfile(dataDir,files{k}),wmRaw,P,key);
        for i = 1:nD
            Iw = embedStore(H,deltas(i),P);
            OC.psnr(i,k)     = psnr(Iw,H.I);
            OC.localMin(i,k) = localPSNR(Iw,H.I,blk);
            for a = 1:nA
                rng(500 + ia(a));                     % reproducible random attacks
                att = attacks{ia(a),2}(Iw);
                if isempty(att), continue; end
                att = fitSize(att,size(H.I,1),size(H.I,2));
                OC.BER(i,a,k) = 100*mean(extractQIM(att,H,deltas(i),P) ~= H.bits);
            end
        end
        fprintf('[operating curves] %d/%d  %s\n',k,nI,files{k});
    end
end

function CV = convStudy(files,dataDir,wmRaw,P,key,delta,iters)
% Encoder/decoder agreement of the local mean vs the number of fixed-point iterations.
%  relAlg : |m used by the encoder - m of the watermarked LL band| / m   (before pixel clipping/8-bit)
%  relSto : same, with the m the decoder computes from the stored 8-bit image
%  margin : resulting shift of z on the used slots, as a fraction of the decision margin delta/4
    nI = numel(files);  nT = numel(iters);  c = 2^P.level*0.5;
    z0 = nan(nT,nI);
    CV = struct('iters',iters,'relAlgMed',z0,'relAlgP99',z0,'relStoMed',z0,'relStoP99',z0, ...
                'marginP99',z0,'berNone',z0,'berJ50',z0,'berJ30',z0,'psnr',z0);
    for k = 1:nI
        H = buildHost(fullfile(dataDir,files{k}),wmRaw,P,key);
        used = cell2mat(cellfun(@(s) s(:),H.slotMap(:),'UniformOutput',false));
        for t = 1:nT
            P2 = P;  P2.fpIter = iters(t);
            [Iw,info] = embedStore(H,delta,P2);
            mEnc = info.m;
            mAlg = localMean(reshape(info.xn,info.size),P2);  mAlg = mAlg(:);
            LLs  = llCoeffs(rgb2lum(Iw),P.level);
            mSto = localMean(LLs,P2);  mSto = mSto(:);
            rA = abs(mEnc(used) - mAlg(used))./mAlg(used);
            rS = abs(mEnc(used) - mSto(used))./mSto(used);
            dz = c*LLs(used).*abs(1./mEnc(used) - 1./mSto(used));
            CV.relAlgMed(t,k) = qtile(rA,0.5);  CV.relAlgP99(t,k) = qtile(rA,0.99);
            CV.relStoMed(t,k) = qtile(rS,0.5);  CV.relStoP99(t,k) = qtile(rS,0.99);
            CV.marginP99(t,k) = qtile(dz/(delta/4),0.99);
            CV.berNone(t,k) = 100*mean(extractQIM(Iw,H,delta,P2) ~= H.bits);
            CV.berJ50(t,k)  = 100*mean(extractQIM(jpegAttack(Iw,50),H,delta,P2) ~= H.bits);
            CV.berJ30(t,k)  = 100*mean(extractQIM(jpegAttack(Iw,30),H,delta,P2) ~= H.bits);
            CV.psnr(t,k)    = psnr(Iw,H.I);
        end
        fprintf('[fixed-point study] %d/%d  %s\n',k,nI,files{k});
    end
end

function [Ex,Ex2] = llMoments(files,dataDir,P)
% First and second moments of the LL coefficients of the luminance (LQIM mu selection)
    s1 = 0;  s2 = 0;  n = 0;
    for k = 1:numel(files)
        I = loadHost(fullfile(dataDir,files{k}),P);
        C = llCoeffs(rgb2lum(I),P.level);
        s1 = s1 + sum(C(:));  s2 = s2 + sum(C(:).^2);  n = n + numel(C);
    end
    Ex = s1/n;  Ex2 = s2/n;
end

function D = runDemo(file,wmRaw,P,key,delta,attacks)
% Re-runs every attack on one test image with the first test key, using the
% same random seeds as the main loop (kk = 1), so the numbers match the table.
    D.H  = buildHost(file,wmRaw,P,key);
    [~,nm,ex] = fileparts(file);  D.name = [nm ex];
    D.Iw = embedStore(D.H,delta,P);
    nAtk = size(attacks,1);
    D.att = cell(nAtk,1);  D.We = cell(nAtk,1);  D.BER = nan(nAtk,1);
    for a = 1:nAtk
        rng(100*1 + a);
        att = attacks{a,2}(D.Iw);
        if isempty(att), continue; end
        att = fitSize(att,size(D.H.I,1),size(D.H.I,2));
        [bitsE,We] = extractQIM(att,D.H,delta,P);
        D.att{a} = att;  D.We{a} = We;  D.BER(a) = mean(bitsE ~= D.H.bits);
    end
end

function I = loadHost(file,P)
% RGB in [0,1], cropped (no interpolation) to a multiple of max(8,2^level)
    I   = toRGB(im2double(imread(file)));
    blk = max(8,2^P.level);
    hh  = blk*floor(size(I,1)/blk);  ww = blk*floor(size(I,2)/blk);
    I   = I(1:hh,1:ww,:);                         % JPEG block alignment kept
end

function H = buildHost(file,wmRaw,P,key)
    I   = loadHost(file,P);
    S   = (size(I,1)/2^P.level)*(size(I,2)/2^P.level);   % slots in the LL sub-band of the luminance
    M   = min(P.Mmax, floor(sqrt(S/(3*sum(P.Rplane)))));
    if M < 4, error('Host image %s is too small.',file); end
    Wref = min(max(imresize(wmRaw,[M M]),0),1);
    bits = bitsFromWM(Wref,P.B);
    H = struct('I',I,'M',M,'S',S,'Wref',Wref,'bits',bits,'file',file);
    H.Wq = wmFromBits(bits,M,P.B);                % quantized reference = what is really embedded
    H = setKey(H,key,P);
end

function H = setKey(H,key,P)
% Key material: slot permutation, whitening sequence, dither
    [H.slotMap,H.pn,H.dith] = makeSlotsUEP(H.S,numel(H.bits),P.B,P.Rplane,key,P.useDither);
    H.bitsEmb = xor(H.bits,H.pn);
    H.key = key;
end

function [Iw,info] = embedStore(H,delta,P)
% Embed, then quantize to 8 bits (what is really stored in a file)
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
% Orthonormal Haar LL at the given level = 2^level * mean of each 2^level x 2^level
% block (identical to iterating dwt2(.,'haar') on even-sized images)
    s = 2^level;  [h,w] = size(Y);
    C = reshape(sum(sum(reshape(Y,s,h/s,s,w/s),1),3),h/s,w/s)/s;
end

function m = localMean(C,P)
% Local mean of the LL band, floored: always above 1e-3 (no division by zero),
% and optionally above mFloorFrac x mid-gray (limits noise amplification in dark areas)
    mid      = 2^P.level*0.5;                       % LL value of mid-gray
    floorVal = max(1e-3, P.mFloorFrac*mid);
    if isinf(P.normWin)                             % normWin = Inf: one GLOBAL mean (global gain estimate)
        m = max(mean(C(:))*ones(size(C)),floorVal);
    else
        m = max(imfilter(C,ones(P.normWin)/P.normWin^2,'replicate'),floorVal);
    end
    % NOTE: a ceiling on m (to weaken embedding in bright smooth regions) was tested and
    % rejected: above the ceiling the scheme is plain QIM again, so gain/gamma invariance
    % is lost exactly in the bright regions (BER ~50 % under gain +/-10 %).
end

function g = rdmNorm(y,P)
% RDM normalizer computed from received coefficients (column scan of the LL band):
% g(k) = ( mean_{i=1..min(L,k-1)} |y(k-i)|^p )^(1/p), g(1) = mid-gray LL value.
% Same rule as in rdmEmbed, so encoder and decoder agree without iterations.
    y  = y(:);  n = numel(y);  c = 2^P.level*0.5;
    cs = [0; cumsum(abs(y).^P.rdmP)];               % cs(j) = sum of the first j-1 terms
    k  = (1:n)';  a = max(1,k-P.rdmL);  cnt = k - a;
    s  = cs(k) - cs(a);                             % sum over y(a..k-1)
    g  = c*ones(n,1);
    v  = cnt > 0;
    g(v) = (s(v)./cnt(v)).^(1/P.rdmP);
    g  = max(g,1e-3);
end

function y = rdmEmbed(x,bitSlot,dith,delta,P)
% Causal RDM: each slot is quantized after normalization by the l_p norm of the
% L previous WATERMARKED coefficients (Perez-Gonzalez et al., IEEE TSP 2005).
% bitSlot(k) = bit carried by coefficient k, NaN for unused coefficients.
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
        if k > L, run = run - ap(k-L); end          % window = y(k-L+1..k) for the next step
    end
end

function sb = slotBits(S,b,slotMap)
% Bit carried by every LL coefficient (NaN = coefficient not used)
    sb = nan(S,1);  B = numel(slotMap);  mp = numel(b)/B;
    for p = 1:B
        bp = b((p-1)*mp+1:p*mp);
        for r = 1:size(slotMap{p},2), sb(slotMap{p}(:,r)) = bp; end
    end
end

function s = lqimScale(P)
% Scale of the companded domain chosen so that one step at mid-gray equals delta in the
% LL domain. It only relabels delta (which is selected by the same PSNR rule anyway).
    c = 2^P.level*0.5;
    s = P.lqimXs*(1 + P.lqimMu*c/P.lqimXs)*log1p(P.lqimMu)/P.lqimMu;
end

function u = lqimFwd(x,P)
% mu-law compression of LQIM (Kalantari & Ahadi, IEEE TIP 2010), Xs = largest LL value
    u = lqimScale(P)*log1p(P.lqimMu*abs(x)/P.lqimXs)/log1p(P.lqimMu);
end

function x = lqimInv(u,P)
    x = P.lqimXs/P.lqimMu*expm1(u/lqimScale(P)*log1p(P.lqimMu));
end

function bits = bitsFromWM(W,B)
% Color watermark (M x M x 3, in [0,1]) -> B MSB bit-planes per channel -> column vector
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
% Key-driven slot allocation with UNEQUAL protection per bit-plane,
% whitening sequence pn and per-slot dither in [0,1) (fraction of delta).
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
% Dithered QIM on the selected slots: bit b in slot n -> lattice delta*k + b*delta/2 + dith(n)*delta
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
    c  = 2^P.level*0.5;                           % mid-gray LL value
    info = struct('m',[],'xn',[],'size',size(LL));
    switch P.method
        case 'qim'
            xn = qimSlots(x,b,slotMap,dith,delta);
        case 'gaininv'
            % z = c * x / localMean(x): a global gain g multiplies x and its local
            % mean alike, so z is unchanged. Fixed-point iterations make the local
            % means of the WATERMARKED band (what the decoder sees) match.
            xn = x;
            for it = 1:P.fpIter
                m  = localMean(reshape(xn,size(LL)),P);  m = m(:);
                xn = qimSlots(x.*c./m,b,slotMap,dith,delta).*m./c;
            end
            info.m = m;                               % local means used for the final quantization
        case 'rdm'
            xn = rdmEmbed(x,slotBits(numel(x),b,slotMap),dith,delta,P);
        case 'lqim'
            xn = lqimInv(qimSlots(lqimFwd(x,P),b,slotMap,dith,delta),P);
        otherwise
            error('Unknown method "%s".',P.method);
    end
    info.xn = xn;
    s  = 2^P.level;
    dY = kron(reshape(xn - x,size(LL)),ones(s))/s;   % exact inverse Haar of an LL-only change
    Iw = I + repmat(dY,1,1,3);                       % same luminance offset on R,G,B
    Iw = min(max(Iw,0),1);
end

function z = toQDomain(LL,P)
% Received LL band -> domain in which the QIM lattices are defined
    c = 2^P.level*0.5;
    switch P.method
        case 'gaininv'
            m = localMean(LL,P);  z = c*LL(:)./m(:);
        case 'rdm'
            x = LL(:);  z = c*x./rdmNorm(x,P);
        case 'lqim'
            z = lqimFwd(LL(:),P);
        otherwise
            z = LL(:);
    end
end

function [bits,We] = extractQIM(Iatt,H,delta,P)
% BLIND extraction: soft-decision averaging over the copies of each bit-plane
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
            soft = soft + (abs(xs-q0) - abs(xs-q1));  % > 0 -> closer to the bit-1 lattice
        end
        bitsv((p-1)*mp+1 : p*mp) = soft > 0;
    end
    bits = xor(bitsv,H.pn);
    We   = wmFromBits(bits,H.M,P.B);
end

function A = fitSize(A,h,w)
% Bring an attacked image back to the host size, anchored at the top-left corner
% (crop if larger, zero-pad if smaller). No re-synchronization is attempted.
    A = A(1:min(end,h),1:min(end,w),:);
    if size(A,1) < h || size(A,2) < w
        A(h,w,end) = 0;
    end
end

function v = ncMetric(W,We)
% zero-mean NC (Pearson correlation)
    a = W(:)-mean(W(:));  b = We(:)-mean(We(:));
    d = sqrt(sum(a.^2))*sqrt(sum(b.^2));
    if d==0, v = 0; else, v = sum(a.*b)/d; end
end

function v = ssimY(A,B)
% SSIM of the host on the luminance channel
    v = ssim(rgb2lum(A),rgb2lum(B));
end

function v = ssimWM(A,B)
% SSIM of the color watermark = mean of the per-channel SSIM
    v = 0;
    for c = 1:3, v = v + ssim(A(:,:,c),B(:,:,c)); end
    v = v/3;
end

function q = qtile(v,p)
% Quantile with linear interpolation, NaNs ignored (no Statistics Toolbox needed)
    v = sort(v(~isnan(v)));
    if isempty(v), q = NaN; return; end
    pos = 1 + (numel(v)-1)*p;
    lo = floor(pos);  hi = ceil(pos);
    q = v(lo) + (pos-lo)*(v(hi)-v(lo));
end

%% ---------------------------- Attacks ----------------------------------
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
    [~,ia] = unique(atk(:,1),'stable');               % avoid duplicates if demoQ is 30/70/90
    atk = atk(ia,:);
end

function A = jpegAttack(I,Q)
    tmp = [tempname '.jpg'];
    imwrite(I,tmp,'Quality',Q);
    A = im2double(imread(tmp));
    delete(tmp);
end

function A = jp2Attack(I,cr)
% Returns [] if JPEG2000 is not supported on this system (reported as NaN)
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
% Scaling 0.5; the receiver is assumed to know the original size
    A = imresize(imresize(I,0.5),[size(I,1) size(I,2)]);
    A = min(max(A,0),1);
end

function A = blockZeroAttack(I)
% Localized damage: a central block covering 10% of the area set to zero
    A = I;
    [h,w,~] = size(I);
    ch = round(sqrt(0.10)*h);  cw = round(sqrt(0.10)*w);
    r0 = round((h-ch)/2)+1;    c0 = round((w-cw)/2)+1;
    A(r0:r0+ch-1,c0:c0+cw-1,:) = 0;
end

function A = cropAlignedAttack(I)
% Real crop: 10% of the area removed from the right/bottom (dimensions change).
% The origin is preserved, so the grid stays aligned.
    [h,w,~] = size(I);
    A = I(1:round(sqrt(0.9)*h),1:round(sqrt(0.9)*w),:);
end

function A = cropDesyncAttack(I)
% Real crop of 4 px from the top-left: shifts the content and breaks the
% synchronization of the block grid (the scheme has no re-synchronization)
    A = I(5:end,5:end,:);
end

function A = rotateAttack(I)
% Rotation by 1 degree, NOT undone before extraction
    A = min(max(imrotate(I,1,'bilinear','crop'),0),1);
end

%% ---------------------------- Display ----------------------------------
function U = upWM(W)
% Nearest-neighbour upscaling by an integer factor: every watermark pixel
% (and every wrong pixel) stays visible as a sharp square
    k = max(1,floor(256/size(W,1)));
    U = imresize(W,k,'nearest');
end

function plotExample(D,wmRaw,aJ,demoQ,ttl,fname)
    h = figure('Name','Example','NumberTitle','off','Color','w','Position',[80 80 1100 720]);
    subplot(2,3,1), imshow(D.H.I),  title('1) Original image');
    subplot(2,3,2), imshow(D.Iw),   title(sprintf('2) After embedding\nPSNR = %.2f dB',psnr(D.Iw,D.H.I)));
    subplot(2,3,3), imshow(D.att{aJ}), title(sprintf('3) After JPEG Q=%d\nPSNR = %.2f dB',demoQ,psnr(D.att{aJ},D.H.I)));
    if size(wmRaw,1) ~= D.H.M      % original differs from the embedded version -> show both
        subplot(2,4,5), imshow(wmRaw), title('Original watermark');
        cW = 6;  cD = 7;  cE = 8;  nc = 4;
        subplot(2,4,cW), imshow(upWM(D.H.Wq)), title(sprintf('Embedded (%dx%d, quantized)',D.H.M,D.H.M));
    else
        cW = 4;  cD = 5;  cE = 6;  nc = 3;
        subplot(2,3,cW), imshow(upWM(D.H.Wq)), title(sprintf('Embedded watermark (%dx%d)',D.H.M,D.H.M));
    end
    dY = abs(rgb2lum(D.Iw) - rgb2lum(D.H.I));
    subplot(2,nc,cD), imshow(min(20*dY,1)), title('Difference |Y_w - Y| \times 20');
    subplot(2,nc,cE), imshow(upWM(D.We{aJ})), title(sprintf('Extracted after JPEG Q=%d\nBER = %.2f%%',demoQ,100*D.BER(aJ)));
    try, sgtitle(sprintf('%s\n%s',ttl,strrep(D.name,'_','\_'))); catch, end
    saveFig(h,fname);
end

function [pmin,p05] = localPSNR(A,B,b)
% PSNR on non-overlapping b x b blocks (RGB, peak 1): worst block and 5th percentile.
% Blocks that are unchanged (MSE = 0) are reported as 100 dB.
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

function plotZoom(D,fname)
% Crop of the smoothest 64x64 region (lowest luminance std): the place where the
% embedding is easiest to see. Shown x4 with nearest-neighbour upscaling.
    Y  = rgb2lum(D.H.I);  [h,w] = size(Y);  b = 64;  st = 32;
    best = Inf;  r0 = 1;  c0 = 1;
    for r = 1:st:h-b+1
        for c = 1:st:w-b+1
            v = std(reshape(Y(r:r+b-1,c:c+b-1),[],1));
            m = mean(reshape(Y(r:r+b-1,c:c+b-1),[],1));
            if v < best && m > 0.05 && m < 0.95      % skip black / white areas (nothing embedded there)
                best = v;  r0 = r;  c0 = c;
            end
        end
    end
    rr = r0:r0+b-1;  cc = c0:c0+b-1;
    A  = D.H.I(rr,cc,:);  Bw = D.Iw(rr,cc,:);
    dY = abs(rgb2lum(Bw) - rgb2lum(A));
    z  = @(X) imresize(X,4,'nearest');
    h = figure('Name','Zoom','NumberTitle','off','Color','w','Position',[80 80 1100 420]);
    subplot(1,3,1), imshow(z(A)),  title(sprintf('Original (rows %d-%d, cols %d-%d)',rr(1),rr(end),cc(1),cc(end)));
    subplot(1,3,2), imshow(z(Bw)), title(sprintf('Watermarked (PSNR of crop %.2f dB)',psnr(Bw,A)));
    subplot(1,3,3), imshow(z(min(20*dY,1))), title('Difference |Y_w - Y| \times 20');
    try, sgtitle(sprintf('Smoothest 64x64 region of %s, zoom x4',strrep(D.name,'_','\_'))); catch, end
    saveFig(h,fname);
end

function plotExtracted(D,attacks,ttl,fname)
    nAtk = size(attacks,1);
    nc = 6;  nr = ceil((nAtk+1)/nc);
    h = figure('Name','Extracted watermarks','NumberTitle','off','Color','w','Position',[60 60 1300 230*nr]);
    subplot(nr,nc,1), imshow(upWM(D.H.Wq)), title('Reference','FontSize',8);
    for a = 1:nAtk
        subplot(nr,nc,a+1);
        if isempty(D.We{a})
            axis off; title(sprintf('%s\n(unavailable)',attacks{a,1}),'FontSize',7);
        else
            imshow(upWM(D.We{a}));
            title(sprintf('%s\nBER=%.2f%%',attacks{a,1},100*D.BER(a)),'FontSize',7);
        end
    end
    try, sgtitle(ttl,'Interpreter','none'); catch, end
    saveFig(h,fname);
end

function surfPlot(X,Y,Z,zlab,fname)
    h = figure('Name',zlab,'NumberTitle','off','Color','w');
    surf(X,Y,Z);
    xlabel('JPEG quality'); ylabel('\Delta'); zlabel(zlab);
    title(zlab); colorbar; view(135,30);
    saveFig(h,fname);
end

function saveFig(h,fname)
% Hide axes toolbars, then 300 dpi export (R2020a+); falls back to saveas
    ax = findall(h,'Type','axes');
    for i = 1:numel(ax)
        try, ax(i).Toolbar.Visible = 'off'; catch, end
    end
    drawnow;
    try
        exportgraphics(h,fname,'Resolution',300);
    catch
        saveas(h,fname);
    end
end
