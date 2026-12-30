function failed = run_all(wanted, lang)
% ============================================================================
% 《从 RBC 到 HANK：用搭积木的方法学习动态随机一般均衡模型》随书代码：一次运行全书模型
% Code for "From RBC to HANK: Building DSGE Models Block by Block": runs every model
%
% 先把 Dynare 7 的 matlab 文件夹加入路径，再在本文件所在的文件夹中运行：
% Add the matlab folder of Dynare 7 to the path, change to this folder, then:
%
%   run_all                     全部 73 种方案 / all 73 variants
%   run_all ch04                以 ch04 开头的文件 / files whose names start with ch04
%   run_all({'ch01','alt_cbam'})
%   run_all('ch04','zh')        用中文注释的代码 / the code with Chinese comments
%
% 方案清单在 variants.csv 中。结果存入 results 文件夹，并与 reference 文件夹中的随书结果比较。
% variants.csv lists the variants. Output goes to results/ and is compared with reference/.
%
% 作者：许文立，澳门城市大学金融学院，wlxu@cityu.edu.mo
% Author: Wenli Xu, Faculty of Finance, City University of Macau, wlxu@cityu.edu.mo
% ============================================================================
if nargin < 1, wanted = {''}; end
if ischar(wanted), wanted = {wanted}; end
if nargin < 2, lang = 'en'; end
if ~exist('dynare','file')
  error('run_all:dynare','找不到 Dynare，请先 addpath / Dynare not found, add it to the path first');
end
if sscanf(dynare_version,'%d',1) < 7
  error('run_all:version','需要 Dynare 7，当前为 / Dynare 7 is required, found: %s',dynare_version);
end
here = fileparts(mfilename('fullpath'));
jobs = variants(fullfile(here,'variants.csv'));
pick = false(size(jobs,1),1);
for j = 1:numel(wanted)      % 按文件名开头挑选 / select by the start of the name
  pick = pick | ~cellfun(@isempty,regexp(jobs(:,1),['^' wanted{j}],'once'));
end
jobs = jobs(pick,:);
if isempty(jobs), error('run_all:none','没有符合的方案 / no variant matches'); end
if ~exist(fullfile(here,'results'),'dir'), mkdir(fullfile(here,'results')); end

start = pwd;  back = onCleanup(@() cd(start));
visible = get(0,'DefaultFigureVisible');  set(0,'DefaultFigureVisible','off');
show = onCleanup(@() set(0,'DefaultFigureVisible',visible));
failed = {};
for j = 1:size(jobs,1)
  [name, file, options] = jobs{j,1:3};
  clock = tic;
  try
    out = solve(fullfile(here,'dynare',lang),file,options);
    store(fullfile(here,'results',[name '.mat']),out);
    note = '';
    old = fullfile(here,'reference',[name '.mat']);
    if exist(old,'file')
      [gap, where] = difference(out,load(old));
      note = sprintf('与随书结果的最大相对差 / max. relative difference %.1e (%s)',gap,where);
      if ~(gap < 1e-4), failed{end+1} = name;  note = [note '  *** 不一致 / DIFFERS']; end %#ok<AGROW>
    end
    fprintf('@@ %-30s %6.1f s  %s\n',name,toc(clock),note);
  catch problem
    failed{end+1} = name; %#ok<AGROW>
    fprintf('@@ %-30s 失败 / FAILED: %s\n',name,problem.message);
  end
end
cd(start);
fprintf('@@ 完成 %d 种，其中 %d 种有问题 / %d variants, %d with problems\n', ...
        size(jobs,1),numel(failed),size(jobs,1),numel(failed));
if nargout == 0
  clear failed
end
end

function out = solve(source, file, options)
% 每种方案都在新的临时文件夹中运行 / each variant runs in a fresh temporary folder
folder = tempname;  copyfile(source,folder);
start = pwd;  tidy = onCleanup(@() leave(start,folder));
cd(folder);  rehash;
evalin('base','clear; clear global');
evalin('base',strtrim(sprintf('dynare %s nolog nograph noclearall %s',file,options)));
global oo_ M_ %#ok<GVMIS>
out = struct('irfs',struct(),'steady',oo_.steady_state,'names',{cellstr(M_.endo_names)}, ...
             'params',M_.params,'pnames',{cellstr(M_.param_names)});
if isfield(oo_,'irfs'), out.irfs = oo_.irfs; end
if isfield(oo_,'var'), out.variance = oo_.var; end
if isfield(oo_,'autocorr') && ~isempty(oo_.autocorr), out.autocorr = oo_.autocorr{1}; end
if evalin('base','exist(''keep'',''var'')') == 1, out.keep = evalin('base','keep'); end
end

function leave(start, folder)
cd(start);
if exist('OCTAVE_VERSION','builtin'), confirm_recursive_rmdir(false,'local'); end
[~, ~] = rmdir(folder,'s');
end

function store(target, out) %#ok<INUSD>
if exist('OCTAVE_VERSION','builtin')
  save('-mat7-binary',target,'-struct','out');
else
  save(target,'-struct','out','-v7');
end
end

function jobs = variants(file)
% 读取方案清单：名称、文件、选项、章节、说明 / name, file, options, section, description
handle = fopen(file,'r');  jobs = cell(0,3);  fgetl(handle);  line = fgetl(handle);
while ischar(line)
  cells = strsplit(line,',','CollapseDelimiters',false);
  jobs(end+1,:) = cells(1:3); %#ok<AGROW>
  line = fgetl(handle);
end
fclose(handle);
end

function [gap, where] = difference(new, old)
% 所有数组的最大相对差。脉冲响应除以自身峰值，协方差除以两个标准差之积，其余除以数组中
% 最大的数（不小于 1）。理论上为零的响应只看绝对差。
% Largest relative difference over all arrays. Impulse responses are divided by their peak,
% covariances by the product of standard deviations, the rest by the largest entry (at least 1).
% Responses that are zero in theory are compared in absolute terms.
[one, keys] = flatten(new);  [two, others] = flatten(old);
if ~isequal(sort(keys),sort(others)), error('输出的变量不同 / the two results have different variables'); end
gap = 0;  where = '-';
for j = 1:numel(keys)
  a = one{j};  b = two{strcmp(others,keys{j})};
  if ~isequal(size(a),size(b)), error('%s 的维数不同 / sizes differ',keys{j}); end
  if isempty(a), continue; end
  if strcmp(keys{j},'variance')
    size0 = sqrt(abs(diag(b)));  size0 = size0*size0';  size0(size0 <= 1e-18) = 1;
  elseif strcmp(keys{j},'autocorr')
    still = diag(old.variance) < 1e-20;  a(still,:) = 0;  a(:,still) = 0;  b(still,:) = 0;  b(:,still) = 0;
    size0 = 1;
  else
    size0 = max(abs(b(:)));
    if ~strncmp(keys{j},'irfs',4) || size0 <= 1e-9, size0 = max(size0,1); end
  end
  worst = max(max(abs(a-b)./size0));
  if ~(worst <= gap), gap = worst;  where = keys{j}; end
end
end

function [values, keys] = flatten(data)
values = {};  keys = {};
for f = fieldnames(data)'
  item = data.(f{1});
  if isstruct(item)
    for g = fieldnames(item)', values{end+1} = item.(g{1});  keys{end+1} = [f{1} '.' g{1}]; end %#ok<AGROW>
  elseif isnumeric(item)
    values{end+1} = item;  keys{end+1} = f{1}; %#ok<AGROW>
  end
end
end
