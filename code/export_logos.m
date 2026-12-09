%% ======================================================================
%  Paper figure: extracted colour watermarks on one test image
%  Rows    : Plain QIM, RDM (L = 50), global-mean QIM, LN-QIM
%  Columns : no attack, JPEG Q=30, gain 0.9, gamma 0.9, contrast stretch,
%            diagonal gain ramp 0.8-1.2, vignetting (corner gain 0.7),
%            crop 10 % (right/bottom), histogram equalization
%  Image   : kodim15, the typical test image of LN-QIM by the median rule of
%            watermark_eval.m (research_summary 4.5), first test key.
%            The same image and key are used for every method (no selection).
%  Each run is re-embedded with its stored configuration and delta, exactly
%  as in extra_attacks.m and export_zoom.m. Under every logo: BER (%) and the
%  zero-mean NC against the quantized (embedded) logo; BER >= 20 % in red.
%  Outputs: results_comparison/figs/extracted_logos.pdf (18 cm wide)
%           results_comparison/extracted_logos_kodim15.csv
%  The core functions below are copied verbatim from watermark_eval.m (v6)
%  and extra_attacks.m.
%% ======================================================================
clc; clear; close all;
imgName = 'kodim15.png';
modes   = {'baseline','rdm_L50','gaininv_wInf','gaininv'};
labels  = {'Plain QIM','RDM, L = 50','Global-mean QIM','LN-QIM'};
atk = { ...
    'No attack',         @(X) X; ...
    'JPEG Q = 30',       @(X) jpegAttack(X,30); ...
    'Gain 0.9',          @(X) min(max(0.9*X,0),1); ...
    'Gamma 0.9',         @(X) X.^0.9; ...
    'Contrast stretch',  @(X) imadjust(X,stretchlim(X),[]); ...
    'Gain ramp',         @(X) min(max(X.*rampMap(size(X),0.8,1.2),0),1); ...
    'Vignetting',        @(X) min(max(X.*vignetteMap(size(X),0.7),0),1); ...
    'Crop 10 %',         @cropAlignedAttack; ...
    'Hist. equal.',      @histeqAttack};
nM = numel(modes);  nA = size(atk,1);
BER = nan(nM,nA);  NC = BER;  WE = cell(nM,nA);  dl = nan(1,nM);  ps = dl;

for i = 1:nM
    f = fullfile(pwd,['results_' modes{i}],'watermark_results.mat');
    if ~exist(f,'file'), error('Missing run: %s',f); end
    L   = load(f,'config');  cfg = L.config;  P = configToP(cfg);
    wmRaw = toRGB(im2double(imread(cfg.wmFile)));
    H   = buildHost(fullfile(cfg.dataDir,imgName),wmRaw,P,cfg.testKeys(1));
    dl(i) = cfg.bestDelta;
    Iw  = embedStore(H,dl(i),P);
    ps(i) = psnr(Iw,H.I);
    for a = 1:nA
        [b,We] = extractQIM(atk{a,2}(Iw),H,dl(i),P);
        BER(i,a) = 100*mean(b ~= H.bits);
        NC(i,a)  = ncMetric(H.Wq,We);
        WE{i,a}  = We;
    end
    if i == 1, Wref = H.Wq; end
end

% console table (to be quoted in the caption / text)
fprintf('\n%s, first test key, %dx%d logo, %d bits\n',imgName,size(Wref,1),size(Wref,2),numel(H.bits));
fprintf('%-18s %6s %8s',' ','delta','PSNR');  fprintf(' %17s',atk{:,1});  fprintf('\n');
for i = 1:nM
    fprintf('%-18s %6.2f %8.2f',labels{i},dl(i),ps(i));
    fprintf('   %6.2f%% %+5.2f',[BER(i,:); NC(i,:)]);  fprintf('\n');
end
outDir = fullfile(pwd,'results_comparison');
rows = {};
for i = 1:nM
    for a = 1:nA, rows(end+1,:) = {labels{i},atk{a,1},dl(i),BER(i,a),NC(i,a)}; end %#ok<AGROW>
end
writetable(cell2table(rows,'VariableNames',{'Method','Attack','Delta','BER_pct','NC'}), ...
    fullfile(outDir,'extracted_logos_kodim15.csv'));

% figure: one row per method, one column per attack
W_cm = 18;  H_cm = 11.4;
fig = figure('Visible','off','Color','w','Units','centimeters','Position',[2 2 W_cm H_cm], ...
    'PaperUnits','centimeters','PaperSize',[W_cm H_cm],'PaperPosition',[0 0 W_cm H_cm]);
t = tiledlayout(fig,nM,nA,'TileSpacing','compact','Padding','compact');
red = [0.75 0.10 0.10];
for i = 1:nM
    for a = 1:nA
        ax = nexttile(t);
        imshow(upWM(WE{i,a}),'Parent',ax);
        % axes kept on (white, no ticks) so that tiledlayout reserves room for the labels
        axis(ax,'on');  set(ax,'XTick',[],'YTick',[],'XColor','w','YColor','w','LineWidth',0.25);
        if i == 1, title(ax,atk{a,1},'FontSize',7,'FontWeight','normal'); end
        if a == 1, ylabel(ax,labels{i},'FontSize',7.5,'FontWeight','bold','Color','k'); end
        col = [0 0 0];  if BER(i,a) >= 20, col = red; end
        xlabel(ax,sprintf('%.2f %%\nNC %.2f',BER(i,a),NC(i,a)),'FontSize',6.5,'Color',col);
    end
end
figDir = fullfile(outDir,'figs');
if ~exist(figDir,'dir'), mkdir(figDir); end
fname = fullfile(figDir,'extracted_logos.pdf');
try
    exportgraphics(fig,fname,'ContentType','vector');
catch
    print(fig,fname,'-dpdf','-painters');
end
close(fig);
fprintf('\nWritten %s\n',fname);

%% ======================================================================
%                          LOCAL FUNCTIONS
%% ======================================================================
function G = rampMap(sz,g0,g1)
% Gain growing linearly along the main diagonal: g0 at the top-left, g1 at the bottom-right
% (diagonal, so that neither the row nor the column scan of RDM is favoured)
    [c,r] = meshgrid(1:sz(2),1:sz(1));
    t = ((r-1)/(sz(1)-1) + (c-1)/(sz(2)-1))/2;
    G = g0 + (g1-g0)*t;
end

function G = vignetteMap(sz,gc)
% Radial quadratic fall-off: gain 1 at the centre, gc in the corners
    [c,r] = meshgrid(1:sz(2),1:sz(1));
    u  = (r-(sz(1)+1)/2)/((sz(1)-1)/2);   v = (c-(sz(2)+1)/2)/((sz(2)-1)/2);
    rr = sqrt(u.^2 + v.^2)/sqrt(2);         % 0 at the centre, 1 in the corners
    G  = 1 - (1-gc)*rr.^2;
end

function P = configToP(cfg)
% Rebuild the parameter struct of watermark_eval.m from a saved configuration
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

function A = jpegAttack(I,Q)
    tmp = [tempname '.jpg'];
    imwrite(I,tmp,'Quality',Q);
    A = im2double(imread(tmp));
    delete(tmp);
end

function A = histeqAttack(I)
    A = I;
    for c = 1:3, A(:,:,c) = histeq(I(:,:,c)); end
end

function A = cropAlignedAttack(I)
% Real crop: 10% of the area removed from the right/bottom (dimensions change).
% The origin is preserved, so the grid stays aligned.
    [h,w,~] = size(I);
    A = I(1:round(sqrt(0.9)*h),1:round(sqrt(0.9)*w),:);
end

function U = upWM(W)
% Nearest-neighbour upscaling by an integer factor: every watermark pixel
% (and every wrong pixel) stays visible as a sharp square
    k = max(1,floor(256/size(W,1)));
    U = imresize(W,k,'nearest');
end
