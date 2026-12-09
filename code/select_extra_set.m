%% select_extra_set.m  -  independent image set for E7 (Reviewer 2, comment 4)
%  Builds a reproducible set of 24 hosts from the 100 DIV2K validation images
%  (DIV2K_valid_HR, PNG, https://data.vision.ee.ethz.ch/cvl/DIV2K/):
%    8 images with the largest bright smooth area,
%    8 images with the largest dark area (among the rest),
%    8 images drawn at random (seed 7) from the rest.
%  Each host is the central 768 x 512 crop (512 x 768 for portrait images), so the
%  payload density equals that of the Kodak hosts and no resampling is applied.
%  Selection uses only image statistics, never watermarking results.
%  Definitions are those of E7_image_statistics.csv: local mean mu of the LL2
%  luminance band over 9 x 9 coefficients (c = 2 is mid-grey);
%    dark          : mu < 0.25c   (mean luminance below 0.125)
%    bright smooth : mu > 1.6c    (mean luminance above 0.8) and local CV < 0.03
clc; clear;
srcDir = '';                               % folder DIV2K_valid_HR
outDir = fullfile(pwd,'extra_set');        % becomes extraDir in revision_experiments.m
nPer   = 8;

if isempty(srcDir), srcDir = uigetdir(pwd,'Select the folder DIV2K_valid_HR'); end
if isequal(srcDir,0), return; end
if ~exist(outDir,'dir'), mkdir(outDir); end
f = dir(fullfile(srcDir,'*.png'));
n = numel(f);
if n == 0, error('No PNG images in %s',srcDir); end
pB = -ones(n,1);  pD = -ones(n,1);  crops = cell(n,1);

for i = 1:n
    I = im2double(imread(fullfile(srcDir,f(i).name)));
    if size(I,3) == 1, I = repmat(I,1,1,3); end
    I = I(:,:,1:3);
    [h,w,~] = size(I);
    if w >= h, ch = 512; cw = 768; else, ch = 768; cw = 512; end
    if h < ch || w < cw, continue; end
    r0 = floor((h-ch)/2) + 1;  c0 = floor((w-cw)/2) + 1;
    J  = I(r0:r0+ch-1, c0:c0+cw-1, :);
    crops{i} = J;
    Y  = 0.299*J(:,:,1) + 0.587*J(:,:,2) + 0.114*J(:,:,3);
    LL = reshape(sum(sum(reshape(Y,4,ch/4,4,cw/4),1),3),ch/4,cw/4)/4;     % as llCoeffs, level 2
    mu = imfilter(LL,ones(9)/81,'replicate');
    sd = sqrt(max(imfilter(LL.^2,ones(9)/81,'replicate') - mu.^2,0));
    pD(i) = 100*mean(mu(:) < 0.5);
    pB(i) = 100*mean(mu(:) > 3.2 & sd(:)./max(mu(:),1e-3) < 0.03);
    fprintf('%-10s bright smooth %5.1f %%   dark %5.1f %%\n',f(i).name,pB(i),pD(i));
end

avail = find(pB >= 0);
[~,o] = sort(pB(avail),'descend');  gB = avail(o(1:nPer));
avail = setdiff(avail,gB);
[~,o] = sort(pD(avail),'descend');  gD = avail(o(1:nPer));
avail = setdiff(avail,gD);
rng(7);  gR = avail(randperm(numel(avail),nPer));

sel = [gB; gD; gR];
grp = [repmat({'bright smooth'},nPer,1); repmat({'dark'},nPer,1); repmat({'random'},nPer,1)];
names = cell(numel(sel),1);
for k = 1:numel(sel)
    [~,b] = fileparts(f(sel(k)).name);
    names{k} = sprintf('div2k_%s.png',b);
    imwrite(crops{sel(k)},fullfile(outDir,names{k}));
end
T = table(names,grp,pB(sel),pD(sel),'VariableNames',{'File','Group','PctBrightSmooth','PctDark'});
writetable(T,fullfile(outDir,'extra_set_selection.csv'));
disp(T);
if min(pB(gB)) < 5,  warning('Some "bright smooth" images have less than 5 %% bright smooth area.'); end
if min(pD(gD)) < 10, warning('Some "dark" images have less than 10 %% dark area.'); end
fprintf('\n%d hosts written to %s\nSet extraDir to this folder in revision_experiments.m.\n',numel(sel),outDir);
