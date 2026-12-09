%% ======================================================================
%  Paper figure: smoothest 64x64 region of one test image, LN-QIM (no floor)
%  Re-embeds with the stored configuration of results_<mode> (first test key)
%  and writes results_comparison/figs/zoom_smooth.pdf (8.8 cm column width).
%  Prints the crop PSNR to be quoted in the text and caption.
%  Core functions are copied verbatim from watermark_eval.m (v6).
%% ======================================================================
clc; clear; close all;
mode    = 'gaininv';          % LN-QIM without floor
imgName = 'kodim15.png';      % typical test image of LN-QIM (research_summary 4.5)
blk = 64;  st = 32;  zoomK = 4;  ampl = 20;

f = fullfile(pwd,['results_' mode],'watermark_results.mat');
L = load(f,'config');  cfg = L.config;  P = configToP(cfg);
wmRaw = toRGB(im2double(imread(cfg.wmFile)));
H  = buildHost(fullfile(cfg.dataDir,imgName),wmRaw,P,cfg.testKeys(1));
Iw = embedStore(H,cfg.bestDelta,P);

% smoothest block (lowest luminance std), skipping near-black / near-white areas (same rule as plotZoom)
Y = rgb2lum(H.I);  [h,w] = size(Y);  best = Inf;  r0 = 1;  c0 = 1;
for r = 1:st:h-blk+1
    for c = 1:st:w-blk+1
        v = Y(r:r+blk-1,c:c+blk-1);
        if std(v(:)) < best && mean(v(:)) > 0.05 && mean(v(:)) < 0.95
            best = std(v(:));  r0 = r;  c0 = c;
        end
    end
end
rr = r0:r0+blk-1;  cc = c0:c0+blk-1;
A  = H.I(rr,cc,:);  B = Iw(rr,cc,:);
dY = abs(rgb2lum(B) - rgb2lum(A));
pc = psnr(B,A);
fprintf('%s, mode %s, delta %.2f: smoothest block rows %d-%d, cols %d-%d, mean luminance %.3f\n', ...
    imgName,mode,cfg.bestDelta,rr(1),rr(end),cc(1),cc(end),mean(mean(rgb2lum(A))));
fprintf('Crop PSNR = %.2f dB | whole-image PSNR = %.2f dB | max |dY| = %.2f grey levels\n', ...
    pc,psnr(Iw,H.I),255*max(dY(:)));

up = @(X) imresize(X,zoomK,'nearest');
fig = figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 8.8 3.6], ...
    'PaperUnits','centimeters','PaperSize',[8.8 3.6],'PaperPosition',[0 0 8.8 3.6]);
t = tiledlayout(fig,1,3,'TileSpacing','tight','Padding','tight');
ims = {up(A), up(B), up(min(ampl*dY,1))};
lab = {'(a)','(b)','(c)'};
for k = 1:3
    ax = nexttile(t);  imshow(ims{k},'Parent',ax);
    title(ax,lab{k},'FontSize',8,'FontWeight','normal');
end
outDir = fullfile(pwd,'results_comparison','figs');
if ~exist(outDir,'dir'), mkdir(outDir); end
fname = fullfile(outDir,'zoom_smooth.pdf');
try
    exportgraphics(fig,fname,'Resolution',600);
catch
    print(fig,fname,'-dpdf','-r600');
end
close(fig);
fprintf('Written %s\n',fname);

%% ======================================================================
function P = configToP(cfg)
    if isfield(cfg,'method'), method = cfg.method;
    elseif cfg.gainInvariant, method = 'gaininv';
    else, method = 'qim';
    end
    P = struct('method',method,'level',cfg.level,'B',cfg.B,'Mmax',cfg.Mmax,'Rplane',cfg.Rplane, ...
        'useDither',cfg.useDither,'gainInvariant',strcmp(method,'gaininv'),'normWin',cfg.normWin, ...
        'mFloorFrac',cfg.mFloorFrac,'fpIter',4,'rdmL',50,'rdmP',2,'lqimMu',NaN,'lqimXs',2^cfg.level);
    flds = {'fpIter','rdmL','rdmP','lqimMu','lqimXs'};
    for j = 1:numel(flds)
        if isfield(cfg,flds{j}), P.(flds{j}) = cfg.(flds{j}); end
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
