%% =========================================================================
% WiFi 802.11a 完整信号调制流程仿真
% =========================================================================
% 功能：模拟 IEEE 802.11a (20MHz模式) 从随机比特序列到射频信号的完整过程
%
% 流程覆盖：
%   比特生成 → 扰码 → 卷积编码 → 交织 → 星座映射 → 导频插入 →
%   子载波映射 → IFFT (OFDM调制) → 添加CP → 加窗 →
%   【重点】脉冲成形滤波对比（升余弦 vs 矩形滤波器）→ IQ调制 → DAC建模
%
% 关键对比：
%   升余弦滤波器 vs 矩形滤波器 —— 对时域波形、频谱、带外抑制的影响
% =========================================================================

clear; close all; clc;

%% =========================================================================
% 第1步：802.11a 系统参数配置
% =========================================================================
fprintf('========== 802.11a 完整信号调制流程 ==========\n\n');

% --- 基础参数 ---
BW          = 20e6;             % 信道带宽 20 MHz
N_fft       = 64;               % FFT/IFFT 点数
N_cp        = 16;               % 循环前缀长度 (0.8 us)
N_used      = 52;               % 使用的子载波数
N_data      = 48;               % 数据子载波数
N_pilot     = 4;                % 导频子载波数
delta_f     = BW / N_fft;       % 子载波间隔 = 312.5 kHz
T_fft       = 1 / delta_f;      % 有效符号长度 = 3.2 us
T_cp        = T_fft * N_cp / N_fft;  % CP 时长 = 0.8 us
T_sym       = T_fft + T_cp;     % 完整 OFDM 符号时长 = 4.0 us
fs          = BW;               % 基带采样率 = 20 MHz
Ts          = 1 / fs;           % 采样周期 = 50 ns

% --- 调制参数（可切换） ---
mod_type    = 'QPSK';           % 'BPSK' | 'QPSK' | '16QAM' | '64QAM'
N_bpsc      = 2;                % bits per subcarrier (QPSK=2)
N_cbps      = N_data * N_bpsc;  % coded bits per OFDM symbol (48*2=96)

% --- 编码参数 ---
code_rate   = 1/2;              % 卷积码码率
N_dbps      = N_cbps * code_rate; % data bits per OFDM symbol (48)

% --- 仿真参数 ---
N_sym       = 8;                % 模拟的 OFDM 符号数
N_total_bits = N_dbps * N_sym;  % 总比特数

% --- 脉冲成形参数 ---
beta        = 0.5;              % 升余弦滚降系数 (0~1)
sps         = 8;                % 上采样倍数 (samples per symbol)
filter_span = 6;                % 滤波器跨度 (符号数)

% --- 显示系统参数 ---
fprintf('系统参数:\n');
fprintf('  信道带宽:       %d MHz\n', BW/1e6);
fprintf('  FFT点数:        %d\n', N_fft);
fprintf('  CP长度:         %d 采样点\n', N_cp);
fprintf('  数据子载波:     %d\n', N_data);
fprintf('  导频子载波:     %d\n', N_pilot);
fprintf('  子载波间隔:     %.1f kHz\n', delta_f/1e3);
fprintf('  OFDM符号时长:   %.1f us\n', T_sym*1e6);
fprintf('  调制方式:       %s\n', mod_type);
fprintf('  编码码率:       %.0f/%.0f\n', code_rate*2, 2);
fprintf('  每符号数据比特: %d\n', N_dbps);
fprintf('  仿真符号数:     %d\n', N_sym);
fprintf('  总比特数:       %d\n\n', N_total_bits);

%% =========================================================================
% 第2步：生成随机比特序列
% =========================================================================
fprintf('第2步：生成随机比特序列...\n');
rng(42);  % 固定随机种子，保证可重复
tx_bits = randi([0 1], N_total_bits, 1);

% --- 可视化：前64个比特 ---
figure('Name', '原始比特序列', 'NumberTitle', 'off');
subplot(2,1,1);
stem(0:63, tx_bits(1:64), 'LineWidth', 1.2, 'MarkerSize', 4);
xlabel('比特序号'); ylabel('比特值');
title(sprintf('原始随机比特序列（前64比特，共%d比特）', N_total_bits));
grid on; ylim([-0.2 1.2]); xlim([-1 64]);
subplot(2,1,2);
histogram(tx_bits, 3, 'FaceColor', [0.2 0.4 0.7]);
xlabel('比特值'); ylabel('出现次数');
title('比特分布统计 (0/1 均衡性检查)');
grid on;
fprintf('  0的个数: %d, 1的个数: %d\n\n', sum(tx_bits==0), sum(tx_bits==1));

%% =========================================================================
% 第3步：扰码 (Scrambling)
% =========================================================================
% 802.11a 使用长度127的帧同步扰码器
% 生成多项式: S(x) = x^7 + x^4 + 1
% 目的: 避免长连0/1导致时钟同步困难, 使频谱更加平坦
fprintf('第3步：扰码 (802.11 127-bit scrambler)...\n');

scrambler = comm.Scrambler(...
    'CalculationBase', 2, ...
    'Polynomial', [1 0 0 1 0 0 0 1], ...            % x^7 + x^4 + 1 (MSB→LSB)
    'InitialConditions', [1 0 1 1 1 0 1]);          % 伪随机初始状态
scrambled_bits = scrambler(tx_bits);

% 扰码前后对比
fprintf('  扰码前前8bit: [%s]\n', num2str(tx_bits(1:8)'));
fprintf('  扰码后前8bit: [%s]\n\n', num2str(scrambled_bits(1:8)'));

%% =========================================================================
% 第4步：卷积编码 (Convolutional Encoding)
% =========================================================================
% 802.11a 使用约束长度 K=7, 码率 R=1/2 的卷积码
% 生成多项式: g0=133_octal (1011011), g1=171_octal (1111001)
% 目的: 前向纠错(FEC), 在接收端可以通过Viterbi译码纠正传输错误
fprintf('第4步：卷积编码 (K=7, R=1/2)...\n');

trellis = poly2trellis(7, [133 171]);  % 802.11a 标准卷积码
% 需要添加尾比特（6个0）将编码器归零
padded_bits = [scrambled_bits; zeros(6, 1)];
encoded_bits = convenc(padded_bits, trellis);

fprintf('  编码前: %d bits → 编码后: %d bits (含尾比特)\n', ...
    length(scrambled_bits), length(encoded_bits));
fprintf('  实际码率: %.3f\n\n', length(scrambled_bits)/length(encoded_bits));

%% =========================================================================
% 第5步：交织 (Interleaving)
% =========================================================================
% 802.11a 块交织器：两步置换
% 目的: 将突发错误分散到不同子载波，提高纠错能力
% 第1步: i = (N_cbps/16)*(k mod 16) + floor(k/16)
% 第2步: j = s*floor(i/s) + mod(i+N_cbps-floor(16*i/N_cbps), s)
%        其中 s = max(N_bpsc/2, 1)
fprintf('第5步：交织 (802.11 block interleaver)...\n');

% 处理整数个 OFDM 符号的编码比特
N_encoded_sym = N_cbps;  % 每个符号的编码比特数
N_symbols = floor(length(encoded_bits) / N_encoded_sym);
encoded_bits_trim = encoded_bits(1 : N_symbols * N_encoded_sym);

interleaved_bits = zeros(size(encoded_bits_trim));
s = max(N_bpsc / 2, 1);

for sym = 1:N_symbols
    sym_bits = encoded_bits_trim((sym-1)*N_encoded_sym + 1 : sym*N_encoded_sym);

    % 第1步置换
    k_idx = 0:N_cbps-1;
    i_idx = (N_cbps/16) * mod(k_idx, 16) + floor(k_idx/16);

    % 第2步置换
    j_idx = s * floor(i_idx/s) + mod(i_idx + N_cbps - floor(16*i_idx/N_cbps), s);

    interleaved_bits((sym-1)*N_encoded_sym + j_idx + 1) = sym_bits(i_idx + 1);
end

fprintf('  交织前前16bit: [%s]\n', num2str(encoded_bits_trim(1:16)'));
fprintf('  交织后前16bit: [%s]\n\n', num2str(interleaved_bits(1:16)'));

%% =========================================================================
% 第6步：星座映射 (Constellation Mapping)
% =========================================================================
% 将比特分组映射到复星座点 (BPSK / QPSK / 16-QAM / 64-QAM)
% 使用 Gray 编码使得相邻星座点只有1bit差异
fprintf('第6步：星座映射 (%s)...\n', mod_type);

% 计算每个符号能承载的比特组数
N_sym_total = floor(length(interleaved_bits) / N_bpsc);
bits_for_mod = interleaved_bits(1 : N_sym_total * N_bpsc);

% 重塑为 (N_bpsc × N_sym_total) 矩阵，每列一组比特
bits_matrix = reshape(bits_for_mod, N_bpsc, N_sym_total)';

% 转换为十进制符号索引
sym_indices = bi2de(bits_matrix, 'left-msb');

% 星座映射
switch mod_type
    case 'BPSK'
        constellation = [-1; 1];  % BPSK: {0→-1, 1→+1}
        sym_indices = sym_indices + 1;  % MATLAB 1-based
        mapped_syms = constellation(sym_indices);
    case 'QPSK'
        % QPSK Gray: 00→(1+1j), 01→(-1+1j), 10→(1-1j), 11→(-1-1j)
        mapped_syms = qammod(sym_indices, 4, 'InputType', 'integer', ...
            'UnitAveragePower', true);
    case '16QAM'
        mapped_syms = qammod(sym_indices, 16, 'InputType', 'integer', ...
            'UnitAveragePower', true);
    case '64QAM'
        mapped_syms = qammod(sym_indices, 64, 'InputType', 'integer', ...
            'UnitAveragePower', true);
end

fprintf('  调制符号数: %d\n', length(mapped_syms));
fprintf('  平均功率: %.2f\n\n', mean(abs(mapped_syms).^2));

% --- 可视化：星座图 ---
figure('Name', '星座图', 'NumberTitle', 'off');
scatter(real(mapped_syms), imag(mapped_syms), 36, 'b', 'filled');
hold on;
scatter(real(unique(mapped_syms)), imag(unique(mapped_syms)), ...
    100, 'r', 'LineWidth', 1.5);
xlabel('I (同相分量)'); ylabel('Q (正交分量)');
title([mod_type ' 星座图 (Gray编码)']);
grid on; axis equal;
line([-1.5 1.5], [0 0], 'Color', [0.5 0.5 0.5], 'LineStyle', ':');
line([0 0], [-1.5 1.5], 'Color', [0.5 0.5 0.5], 'LineStyle', ':');
xlim([-1.5 1.5]); ylim([-1.5 1.5]);
hold off;

%% =========================================================================
% 第7步：导频插入与子载波映射
% =========================================================================
% 802.11a 64子载波分配:
%   - DC载波 (索引0): 置零, 避免射频载波泄露
%   - 数据载波: -26:-22, -20:-8, -6:-1, 1:6, 8:20, 22:26 (共48个)
%   - 导频载波: -21, -7, 7, 21 (共4个, 发送已知BPSK符号)
%   - 保护带: -32:-27, 27:31 (共11个, 置零)
%   - DC(索引0): 置零
fprintf('第7步：导频插入与子载波映射...\n');

% 子载波索引定义 (IEEE 802.11a, k=-32..31)
% MATLAB IFFT索引: [1]=DC, [2:33]=正频, [34:64]=负频
data_idx_k = [-26:-22, -20:-8, -6:-1, 1:6, 8:20, 22:26];  % k值, 48个
pilot_idx_k = [-21, -7, 7, 21];                              % k值, 4个

% 将k值转换为MATLAB IFFT索引
k2matlab = @(k) mod(k, N_fft) + 1;  % k=0→1, k>0→k+1, k<0→k+N_fft+1
data_idx_matlab = k2matlab(data_idx_k);
pilot_idx_matlab = k2matlab(pilot_idx_k);

% 导频序列 (802.11a 使用 PN 序列控制导频极性)
% 简化: 使用固定BPSK导频 [+1, +1, +1, -1]
pilot_seq = repmat([1; 1; 1; -1], 1, ceil(N_sym_total/N_data));

fprintf('  数据子载波索引 (k值): %d个\n', length(data_idx_k));
fprintf('  导频子载波索引 (k值): [%s]\n', num2str(pilot_idx_k));
fprintf('  DC载波: 置零\n');
fprintf('  保护带子载波: 置零\n\n');

% 构建频域符号矩阵 (64 × N_symbols)
N_ofdm_syms = ceil(N_sym_total / N_data);
freq_grid = zeros(N_fft, N_ofdm_syms);

% 填入数据和导频
data_sym_idx = 1;
for sym = 1:N_ofdm_syms
    % 填入数据符号
    end_idx = min(data_sym_idx + N_data - 1, length(mapped_syms));
    syms_this = mapped_syms(data_sym_idx:end_idx);
    freq_grid(data_idx_matlab(1:length(syms_this)), sym) = syms_this;

    % 填入导频符号 (BPSK, ±1)
    freq_grid(pilot_idx_matlab, sym) = pilot_seq(:, sym);

    data_sym_idx = data_sym_idx + N_data;
end

% --- 可视化：子载波分配 ---
figure('Name', '子载波分配', 'NumberTitle', 'off');
subplot(2,1,1);
k_axis = -32:31;
stem(k_axis, abs(freq_grid(:, 1)), 'b', 'LineWidth', 1.2, 'MarkerSize', 4);
hold on;
stem(pilot_idx_k, abs(freq_grid(pilot_idx_matlab, 1)), 'r', ...
    'LineWidth', 1.5, 'MarkerSize', 6);
xlabel('子载波索引 k'); ylabel('幅度');
title('频域子载波分配 (第1个OFDM符号)');
legend('数据载波', '导频载波', 'Location', 'north');
grid on;
subplot(2,1,2);
imagesc(1:N_ofdm_syms, k_axis, abs(freq_grid));
xlabel('OFDM 符号序号'); ylabel('子载波索引 k');
title('时频资源网格 (幅度)');
colorbar; colormap('hot');

%% =========================================================================
% 第8步：OFDM 调制 (IFFT)
% =========================================================================
% IFFT 将频域子载波转换为时域信号
% 64点IFFT: 频域64个复数 → 时域64个时域采样点
% 这是 OFDM 的核心: 子载波正交 → 每个子载波在时域是一个正弦波
fprintf('第8步：OFDM调制 (64点IFFT)...\n');

% IFFT 并归一化 (保持功率)
time_grid = ifft(ifftshift(freq_grid, 1), N_fft, 1) * sqrt(N_fft);

fprintf('  频域维度: %d × %d (子载波 × 符号)\n', size(freq_grid));
fprintf('  时域维度: %d × %d (采样点 × 符号)\n', size(time_grid));

% --- 可视化：单个OFDM符号的I/Q分量 ---
figure('Name', 'OFDM符号时域波形 (IFFT输出)', 'NumberTitle', 'off');
t_fft = (0:N_fft-1) * Ts * 1e6;  % us
subplot(2,1,1);
plot(t_fft, real(time_grid(:, 1)), 'b-', 'LineWidth', 1.2);
xlabel('时间 (us)'); ylabel('幅度');
title('单个OFDM符号 - I分量 (同相)');
grid on; xlim([0 3.2]);
subplot(2,1,2);
plot(t_fft, imag(time_grid(:, 1)), 'r-', 'LineWidth', 1.2);
xlabel('时间 (us)'); ylabel('幅度');
title('单个OFDM符号 - Q分量 (正交)');
grid on; xlim([0 3.2]);

%% =========================================================================
% 第9步：添加循环前缀 (Cyclic Prefix)
% =========================================================================
% CP = 复制IFFT输出末尾N_cp个采样点, 放在符号前面
% 目的:
%   1. 对抗多径时延扩展 (将线性卷积变为循环卷积)
%   2. 保持子载波正交性
%   3. 提供符号间保护间隔
fprintf('第9步：添加循环前缀 (CP)...\n');

N_samples_per_sym = N_fft + N_cp;  % 80 samples per OFDM symbol
tx_time = zeros(N_ofdm_syms * N_samples_per_sym, 1);

for sym = 1:N_ofdm_syms
    sym_time = time_grid(:, sym);
    sym_with_cp = [sym_time(end-N_cp+1:end); sym_time];  % CP + data
    tx_time((sym-1)*N_samples_per_sym + 1 : sym*N_samples_per_sym) = sym_with_cp;
end

t_tx = (0:length(tx_time)-1) * Ts * 1e6;  % us
fprintf('  每个OFDM符号: %d 采样点 (CP=%d + 数据=%d)\n', ...
    N_samples_per_sym, N_cp, N_fft);
fprintf('  总基带信号长度: %d 采样点 (%.1f us)\n\n', ...
    length(tx_time), length(tx_time)*Ts*1e6);

% --- 可视化：带CP的OFDM符号 ---
figure('Name', '带CP的OFDM符号', 'NumberTitle', 'off');
plot_range = 1:N_samples_per_sym*2;  % 前两个符号
plot(t_tx(plot_range)*1e6, real(tx_time(plot_range)), 'b-', 'LineWidth', 1);
hold on;
% 标注CP区域
for sym = 1:2
    cp_start = (sym-1) * N_samples_per_sym * Ts * 1e6;
    cp_end = cp_start + N_cp * Ts * 1e6;
    sym_end = sym * N_samples_per_sym * Ts * 1e6;
    yl = ylim;
    fill([cp_start cp_end cp_end cp_start], ...
         [yl(1) yl(1) yl(2) yl(2)], 'r', ...
         'FaceAlpha', 0.15, 'EdgeColor', 'none');
    line([cp_end cp_end], yl, 'Color', 'r', 'LineStyle', '--');
    text(cp_start + (cp_end-cp_start)/2, yl(2)*0.9, 'CP', ...
        'HorizontalAlignment', 'center', 'Color', 'r', 'FontWeight', 'bold');
    text(cp_end + (sym_end-cp_end)/2, yl(2)*0.9, '数据', ...
        'HorizontalAlignment', 'center', 'Color', 'b', 'FontWeight', 'bold');
end
xlabel('时间 (us)'); ylabel('幅度');
title('带循环前缀的OFDM时域信号 (前2个符号)');
grid on; hold off;

%% =========================================================================
% 第10步：OFDM 符号加窗 (Windowing)
% =========================================================================
% 802.11a 使用升余弦窗平滑符号边界, 减少带外发射
% 窗函数: 前N_window点上升沿 + 中间平坦 + 后N_window点下降沿
% 相邻符号的窗尾和窗头重叠相加
fprintf('第10步：OFDM符号加窗 (Raised Cosine Window)...\n');

N_window = 4;  % 窗过渡带长度 (采样点)
rc_window = ones(N_samples_per_sym, 1);
% 上升沿
rc_window(1:N_window) = 0.5 * (1 - cos(pi * (0:N_window-1)' / N_window));
% 下降沿
rc_window(end-N_window+1:end) = 0.5 * (1 + cos(pi * (0:N_window-1)' / N_window));

% 对每个OFDM符号加窗, 并进行重叠相加 (Overlap-and-Add)
tx_windowed = zeros(N_ofdm_syms * N_samples_per_sym + N_window, 1);
for sym = 1:N_ofdm_syms
    sym_start = (sym-1) * N_samples_per_sym + 1;
    sym_end = sym * N_samples_per_sym;
    sym_data = tx_time(sym_start:sym_end);
    tx_windowed(sym_start:sym_end+N_window) = ...
        tx_windowed(sym_start:sym_end+N_window) + [sym_data .* rc_window; zeros(N_window,1)];
end

% 截断有效的加窗信号
tx_windowed = tx_windowed(1:N_ofdm_syms * N_samples_per_sym);

% --- 可视化：窗函数与加窗效果 ---
figure('Name', 'OFDM符号加窗', 'NumberTitle', 'off');
subplot(2,2,1);
plot((0:N_samples_per_sym-1), rc_window, 'b-', 'LineWidth', 1.5);
xlabel('采样点'); ylabel('幅度');
title('OFDM符号时域窗函数 (Raised Cosine)');
grid on; xlim([0 N_samples_per_sym-1]);
subplot(2,2,2);
% 展示加窗前后的符号边界
sym_boundary = N_samples_per_sym;
plot_range_win = sym_boundary-20 : sym_boundary+20;
if max(plot_range_win) <= length(tx_time)
    plot((plot_range_win-1), real(tx_time(plot_range_win)), 'b-', ...
        'LineWidth', 1.2, 'DisplayName', '加窗前');
    hold on;
    if max(plot_range_win) <= length(tx_windowed)
        plot((plot_range_win-1), real(tx_windowed(plot_range_win)), 'r-', ...
            'LineWidth', 1.2, 'DisplayName', '加窗后');
    end
    legend; xlabel('采样点'); ylabel('幅度');
    title('符号边界过渡 (加窗前 vs 加窗后)');
    grid on;
end
subplot(2,2,[3 4]);
n_psd_samples = min(length(tx_time), 10*N_samples_per_sym);
[Pxx_unwindowed, f_unwindowed] = pwelch(tx_time(1:n_psd_samples), ...
    [], [], [], fs, 'centered');
[Pxx_windowed, f_windowed] = pwelch(tx_windowed(1:n_psd_samples), ...
    [], [], [], fs, 'centered');
plot(f_unwindowed/1e6, 10*log10(Pxx_unwindowed), 'b-', ...
    'LineWidth', 1.2, 'DisplayName', '未加窗 (矩形窗)');
hold on;
plot(f_windowed/1e6, 10*log10(Pxx_windowed), 'r-', ...
    'LineWidth', 1.2, 'DisplayName', '加窗 (升余弦窗)');
xlabel('频率 (MHz)'); ylabel('功率谱密度 (dB)');
title('加窗对频谱的影响');
legend; grid on; xlim([-15 15]);

fprintf('  窗过渡带长度: %d 采样点\n\n', N_window);

%% =========================================================================
% 第11步：【重点】脉冲成形滤波对比 —— 升余弦 vs 矩形滤波器
% =========================================================================
% 这是本仿真的核心对比部分
%
% 背景知识:
%   数字序列 → 模拟波形的过程中, 脉冲成形滤波器决定了:
%     1. 信号带宽
%     2. 带外辐射 (邻道干扰)
%     3. 码间串扰 (ISI)
%     4. 频谱效率
%
% 矩形滤波器 (ZOH/零阶保持):
%   - 时域: 每个采样值保持Ts时间, 输出阶梯波形
%   - 频域: sinc(f·Ts) 包络, 旁瓣衰减慢 (~13 dB/decade)
%   - 问题: 带外辐射大, 干扰邻道
%
% 升余弦滤波器 (Raised Cosine):
%   - 时域: 平滑插值, 过渡更连续
%   - 频域: 严格带限, 旁瓣快速滚降
%   - 优点: 无ISI (满足Nyquist第一准则), 带外抑制好
% =========================================================================
fprintf('第11步：【重点对比】脉冲成形滤波 —— 升余弦 vs 矩形滤波器...\n');
fprintf('  滚降系数 β = %.1f\n', beta);
fprintf('  上采样倍数 = %d\n', sps);

% --- 11.1 设计升余弦滤波器 ---
% 使用 MATLAB rcosdesign 设计平方根升余弦 (用于收发匹配滤波)
% 发射端用根升余弦, 接收端用根升余弦 → 等效升余弦 (满足无ISI条件)
rc_filter = rcosdesign(beta, filter_span, sps, 'normal');  % 升余弦 (非根升余弦)
% 注意: 使用 'normal' 直接得到升余弦 (用于演示, 实际系统常用 sqrt)

% 矩形滤波器 (相当于零阶保持: 每个输入样本保持sps个相同输出)
rect_filter = ones(sps, 1) / sqrt(sps);  % 矩形脉冲, 归一化能量

% --- 11.2 滤波器脉冲响应对比 ---
figure('Name', '【重点】脉冲成形滤波器对比', 'NumberTitle', 'off');

% 时域冲激响应
t_filter = (-filter_span*sps/2 : filter_span*sps/2) / sps;  % 符号单位
subplot(2,2,1);
plot(t_filter, rc_filter, 'b-', 'LineWidth', 1.8);
hold on;
% 矩形脉冲 (对齐中心)
t_rect = (-sps/2 : sps/2-1) / sps;
plot([t_rect(1) t_rect(1) t_rect(end) t_rect(end)], ...
     [0 max(rect_filter) max(rect_filter) 0], 'r-', 'LineWidth', 1.8);
plot(t_filter, zeros(size(t_filter)), 'k--');
xlabel('时间 (符号周期 T_s)'); ylabel('幅度');
title('滤波器冲激响应 h(t)');
legend('升余弦 (β=0.5)', '矩形 (ZOH)', 'Location', 'best');
grid on;

% 频域响应
subplot(2,2,2);
N_fft_filter = 1024;
H_rc = fftshift(fft(rc_filter, N_fft_filter));
H_rect = fftshift(fft(rect_filter, N_fft_filter));
f_filter = (-N_fft_filter/2 : N_fft_filter/2-1) / N_fft_filter * sps;  % 归一化频率

plot(f_filter, 20*log10(abs(H_rc)/max(abs(H_rc))), 'b-', 'LineWidth', 1.8);
hold on;
plot(f_filter, 20*log10(abs(H_rect)/max(abs(H_rect))), 'r-', 'LineWidth', 1.8);
xlabel('归一化频率 f·T_s'); ylabel('幅度 (dB)');
title('滤波器频率响应 |H(f)|');
legend('升余弦', '矩形', 'Location', 'best');
grid on; ylim([-80 5]); xlim([-3 3]);

% --- 11.3 对OFDM信号施加滤波器 ---
% 上采样 + 滤波
tx_upsampled = upsample(tx_time, sps);

% 升余弦滤波 + 延迟补偿
tx_rc_full = filter(rc_filter, 1, tx_upsampled);
delay_rc = floor(length(rc_filter) / 2);
tx_rc = tx_rc_full(delay_rc+1 : end);  % 只去除前向延迟

% 矩形滤波 (ZOH) + 延迟补偿
tx_rect_full = filter(rect_filter, 1, tx_upsampled);
delay_rect = floor(length(rect_filter) / 2);
tx_rect = tx_rect_full(delay_rect+1 : end);

% 确保两者等长 (取最小公共长度)
N_target = min(length(tx_rc), length(tx_rect));
tx_rc = tx_rc(1:N_target);
tx_rect = tx_rect(1:N_target);

fs_upsampled = fs * sps;  % 上采样后的采样率
t_upsampled_us = (0:length(tx_rc)-1) / fs_upsampled * 1e6;

% --- 11.4 时域波形对比 ---
subplot(2,2,3);
plot_idx = 1:min(200, length(tx_rc));

plot(t_upsampled_us(plot_idx), real(tx_rc(plot_idx)), 'b-', 'LineWidth', 1.2);
hold on;
plot(t_upsampled_us(plot_idx), real(tx_rect(plot_idx)), 'r-', 'LineWidth', 1.2);
xlabel('时间 (us)'); ylabel('幅度');
title('滤波后时域波形对比 (I分量)');
legend('升余弦滤波', '矩形滤波', 'Location', 'best');
grid on;

% --- 11.5 功率谱密度 (PSD) 对比 ---
subplot(2,2,4);
[Pxx_rc, f_rc] = pwelch(tx_rc, [], [], [], fs_upsampled, 'centered');
[Pxx_rect, f_rect] = pwelch(tx_rect, [], [], [], fs_upsampled, 'centered');

plot(f_rc/1e6, 10*log10(Pxx_rc), 'b-', 'LineWidth', 1.8);
hold on;
plot(f_rect/1e6, 10*log10(Pxx_rect), 'r-', 'LineWidth', 1.8);
% 标注带宽边界 (10 MHz = BW/2)
xline(-10, 'g--', 'LineWidth', 1);
xline(10, 'g--', 'LineWidth', 1, 'DisplayName', '信道边界 (±10MHz)');
xlabel('频率 (MHz)'); ylabel('功率谱密度 (dB)');
title('功率谱密度对比 (PSD)');
legend('升余弦滤波', '矩形滤波', '信道边界', 'Location', 'best');
grid on; xlim([-40 40]);

sgtitle('【重点对比】升余弦滤波器 vs 矩形滤波器');

% --- 11.6 带外抑制详细对比 ---
figure('Name', '【重点】带外发射对比', 'NumberTitle', 'off');
subplot(2,1,1);
% 归一化到带内功率
Pxx_rc_norm = Pxx_rc / max(Pxx_rc);
Pxx_rect_norm = Pxx_rect / max(Pxx_rect);

plot(f_rc/1e6, 10*log10(Pxx_rc_norm), 'b-', 'LineWidth', 1.8);
hold on;
plot(f_rect/1e6, 10*log10(Pxx_rect_norm), 'r-', 'LineWidth', 1.8);

% 标注关键频率区域
band_edge = BW/2 / 1e6;  % 10 MHz
xline(-band_edge, 'g--', 'LineWidth', 1.5);
xline(band_edge, 'g--', 'LineWidth', 1.5);
% 标注邻道
xline(-band_edge*2, 'm:', 'LineWidth', 1);
xline(band_edge*2, 'm:', 'LineWidth', 1);

xlabel('频率 (MHz)'); ylabel('归一化功率谱密度 (dB)');
title('带外发射对比: 升余弦 vs 矩形滤波器');
legend('升余弦滤波', '矩形滤波', '信道边界 (±10MHz)', '邻道边界 (±20MHz)', ...
    'Location', 'south');
grid on; xlim([-30 30]); ylim([-100 5]);

% 标注带外抑制数值
[~, idx_band_edge] = min(abs(f_rc/1e6 - band_edge));
[~, idx_adj_channel] = min(abs(f_rc/1e6 - band_edge*2));

subplot(2,1,2);
% 直方图对比带外功率
freq_outband = abs(f_rc/1e6) > band_edge & abs(f_rc/1e6) < band_edge*2;
outband_power_rc = sum(Pxx_rc(freq_outband));
outband_power_rect = sum(Pxx_rect(freq_outband));

bar_data = [outband_power_rc, outband_power_rect];
bar_labels = {'升余弦滤波', '矩形滤波'};
bar_colors = [0 0.2 0.6; 0.8 0.2 0.2];
b = bar(1:2, bar_data, 'FaceColor', 'flat');
b.CData = bar_colors;
set(gca, 'XTickLabel', bar_labels);
ylabel('邻道泄露功率');
title(sprintf(['邻道 (%.0f-%.0f MHz) 泄露功率对比\n' ...
    '矩形/升余弦 = %.1f (矩形带外泄露是升余弦的 %.1f 倍)'], ...
    band_edge, band_edge*2, outband_power_rect/outband_power_rc, ...
    outband_power_rect/outband_power_rc));
grid on;

fprintf('  邻道泄露功率: 升余弦 = %.4g, 矩形 = %.4g\n', ...
    outband_power_rc, outband_power_rect);
fprintf('  矩形滤波带外泄露是升余弦的 %.1f 倍!\n\n', ...
    outband_power_rect/outband_power_rc);

% --- 11.7 时域细节对比 (局部放大) ---
figure('Name', '【重点】时域细节对比', 'NumberTitle', 'off');
detail_start = 100;
detail_len = 80;

subplot(2,2,1);
plot(t_upsampled_us(detail_start:detail_start+detail_len), ...
    real(tx_rc(detail_start:detail_start+detail_len)), 'b-o', ...
    'LineWidth', 1.2, 'MarkerSize', 3);
xlabel('时间 (us)'); ylabel('幅度');
title('升余弦滤波 - 时域细节');
grid on;

subplot(2,2,2);
plot(t_upsampled_us(detail_start:detail_start+detail_len), ...
    real(tx_rect(detail_start:detail_start+detail_len)), 'r-s', ...
    'LineWidth', 1.2, 'MarkerSize', 3);
xlabel('时间 (us)'); ylabel('幅度');
title('矩形滤波 (ZOH) - 时域细节');
grid on;

subplot(2,2,[3 4]);
plot(t_upsampled_us(detail_start:detail_start+detail_len), ...
    real(tx_rc(detail_start:detail_start+detail_len)), 'b-o', ...
    'LineWidth', 1.2, 'MarkerSize', 3, 'DisplayName', '升余弦');
hold on;
plot(t_upsampled_us(detail_start:detail_start+detail_len), ...
    real(tx_rect(detail_start:detail_start+detail_len)), 'r-s', ...
    'LineWidth', 1.2, 'MarkerSize', 3, 'DisplayName', '矩形(ZOH)');
xlabel('时间 (us)'); ylabel('幅度');
title('时域细节叠加对比');
legend;
grid on;

sgtitle('时域细节对比: 升余弦（平滑）vs 矩形/ZOH（阶梯）');

%% =========================================================================
% 第12步：IQ 调制 (上变频到载波频率)
% =========================================================================
% IQ调制将基带复信号上变频到射频载波
% s_RF(t) = Re{ s_bb(t) · e^{j·2π·f_c·t} }
%         = I(t)·cos(2π·f_c·t) - Q(t)·sin(2π·f_c·t)
%
% 使用较低的"可视化载波频率"以方便观察
% 实际 WiFi 载波: 2.4 GHz / 5 GHz
fprintf('第12步：IQ调制 (上变频)...\n');

fc_viz = 40e6;  % 可视化用载波: 40 MHz (方便在图中观察调制效果)
fs_rf = fs_upsampled;  % 保持相同的采样率
t_rf = (0:length(tx_rc)-1)' / fs_rf;

% IQ调制
carrier_cos = cos(2 * pi * fc_viz * t_rf);
carrier_sin = sin(2 * pi * fc_viz * t_rf);

s_rf_rc = real(tx_rc) .* carrier_cos - imag(tx_rc) .* carrier_sin;
s_rf_rect = real(tx_rect) .* carrier_cos - imag(tx_rect) .* carrier_sin;

fprintf('  载波频率 (可视化): %.0f MHz\n', fc_viz/1e6);
fprintf('  RF采样率: %.0f MHz\n\n', fs_rf/1e6);

% --- 可视化：IQ调制效果 ---
figure('Name', 'IQ调制 (上变频)', 'NumberTitle', 'off');

subplot(3,1,1);
plot_viz_samples = min(400, length(t_rf));
plot(t_rf(1:plot_viz_samples)*1e6, real(tx_rc(1:plot_viz_samples)), 'b-', ...
    'LineWidth', 1);
xlabel('时间 (us)'); ylabel('幅度');
title('基带 I(t) 信号 (升余弦滤波后)');
grid on;

subplot(3,1,2);
plot(t_rf(1:plot_viz_samples)*1e6, ...
    real(tx_rc(1:plot_viz_samples)) .* carrier_cos(1:plot_viz_samples), ...
    'b-', 'LineWidth', 0.8);
xlabel('时间 (us)'); ylabel('幅度');
title('I(t) × cos(2π f_c t)');
grid on;

subplot(3,1,3);
plot(t_rf(1:plot_viz_samples)*1e6, s_rf_rc(1:plot_viz_samples), 'b-', ...
    'LineWidth', 0.8);
xlabel('时间 (us)'); ylabel('幅度');
title('RF发射信号 s_{RF}(t) = I·cos - Q·sin');
grid on;

sgtitle('IQ调制过程');

%% =========================================================================
% 第13步：DAC 建模与重构
% =========================================================================
% DAC将数字信号转换为模拟信号
% 过程:
%   1. 量化 (Quantization) — 幅度离散化
%   2. 零阶保持 (ZOH) — 将离散样本保持为阶梯信号
%   3. 重构滤波 (Reconstruction LPF) — 平滑阶梯, 滤除镜像频谱
fprintf('第13步：DAC建模与重构...\n');

% --- 13.1 量化效应 ---
N_bits = 12;  % DAC 分辨率 (典型值 10-14 bit)
signal_max = max(abs(real(tx_rc)));
q_step = 2 * signal_max / (2^N_bits);  % 量化步长
tx_quantized = round(real(tx_rc) / q_step) * q_step;
quant_error = real(tx_rc) - tx_quantized;
sqnr = 10 * log10(var(real(tx_rc)) / var(quant_error));

fprintf('  DAC分辨率: %d bits\n', N_bits);
fprintf('  量化步长: %.3g\n', q_step);
fprintf('  量化信噪比 SQNR: %.1f dB\n\n', sqnr);

% --- 13.2 量化误差分析 ---
figure('Name', 'DAC量化分析', 'NumberTitle', 'off');
subplot(2,2,1);
plot_q = 1:200;
plot(plot_q, real(tx_rc(plot_q)), 'b-', 'LineWidth', 1.2, 'DisplayName', '原始');
hold on;
stairs(plot_q, tx_quantized(plot_q), 'r-', 'LineWidth', 1.2, 'DisplayName', '量化后');
xlabel('采样点'); ylabel('幅度');
title(sprintf('量化效果 (%d-bit DAC, SQNR=%.1f dB)', N_bits, sqnr));
legend; grid on;

subplot(2,2,2);
histogram(quant_error, 50, 'FaceColor', [0.2 0.4 0.7]);
xlabel('量化误差'); ylabel('出现次数');
title('量化误差分布');
grid on;

% --- 13.3 重构滤波器 ---
% 模拟抗镜像低通滤波器 (切比雪夫或巴特沃斯)
% 截止频率 = BW/2 = 10 MHz
lp_filter_order = 6;
lp_cutoff = BW/2 / (fs_rf/2);  % 归一化截止频率
[b_lp, a_lp] = butter(lp_filter_order, lp_cutoff);

% 重构信号: 量化 → 重构滤波
tx_reconstructed = filter(b_lp, a_lp, tx_quantized);

subplot(2,2,3);
plot_q_recon = 1:300;
plot(t_rf(plot_q_recon)*1e6, tx_quantized(plot_q_recon), 'r-', ...
    'LineWidth', 0.8, 'DisplayName', '量化+ZOH');
hold on;
plot(t_rf(plot_q_recon)*1e6, tx_reconstructed(plot_q_recon), 'b-', ...
    'LineWidth', 1.2, 'DisplayName', '重构滤波后');
xlabel('时间 (us)'); ylabel('幅度');
title('DAC输出 → 重构滤波');
legend; grid on;

% --- 13.4 重构前后频谱对比 ---
subplot(2,2,4);
[Pxx_before, f_before] = pwelch(tx_quantized, [], [], [], fs_rf, 'centered');
[Pxx_after, f_after] = pwelch(tx_reconstructed, [], [], [], fs_rf, 'centered');
plot(f_before/1e6, 10*log10(Pxx_before), 'r-', 'LineWidth', 1, ...
    'DisplayName', '重构前 (含镜像)');
hold on;
plot(f_after/1e6, 10*log10(Pxx_after), 'b-', 'LineWidth', 1.5, ...
    'DisplayName', '重构后 (镜像抑制)');
xline(-fs/2/1e6, 'g--'); xline(fs/2/1e6, 'g--');
xlabel('频率 (MHz)'); ylabel('功率谱密度 (dB)');
title('重构滤波器对镜像频谱的抑制');
legend; grid on; xlim([-fs_rf/4/1e6 fs_rf/4/1e6]);

sgtitle('DAC建模: 量化 + 零阶保持 + 重构滤波');

%% =========================================================================
% 第14步：综合对比分析 —— 完整信号链回顾
% =========================================================================
fprintf('第14步：综合对比分析...\n\n');

% --- 最终频谱全景图 ---
figure('Name', '【最终对比】信号频谱全景', 'NumberTitle', 'off');

% 计算各阶段频谱
spectrum_stages = cell(1, 4);
freq_axes = cell(1, 4);
labels_stages = {};

% 阶段1: 基带OFDM (矩形窗, 上采样前)
[Pxx1, f1] = pwelch(tx_time, [], [], [], fs, 'centered');
spectrum_stages{1} = Pxx1; freq_axes{1} = f1;
labels_stages{1} = '基带OFDM (未滤波)';

% 阶段2: 升余弦滤波后
[Pxx2, f2] = pwelch(tx_rc, [], [], [], fs_upsampled, 'centered');
spectrum_stages{2} = Pxx2; freq_axes{2} = f2;
labels_stages{2} = '升余弦滤波';

% 阶段3: 矩形滤波后
[Pxx3, f3] = pwelch(tx_rect, [], [], [], fs_upsampled, 'centered');
spectrum_stages{3} = Pxx3; freq_axes{3} = f3;
labels_stages{3} = '矩形滤波 (ZOH)';

% 阶段4: IQ调制后
[Pxx4, f4] = pwelch(s_rf_rc, [], [], [], fs_rf, 'centered');
spectrum_stages{4} = Pxx4; freq_axes{4} = f4;
labels_stages{4} = sprintf('IQ调制后 (f_c=%.0fMHz)', fc_viz/1e6);

colors = {'#0072BD', '#4DBEEE', '#D95319', '#77AC30'};
for i = 1:4
    subplot(2,2,i);
    plot(freq_axes{i}/1e6, 10*log10(spectrum_stages{i}/max(spectrum_stages{i})), ...
        'Color', colors{i}, 'LineWidth', 1.5);
    xlabel('频率 (MHz)'); ylabel('归一化 PSD (dB)');
    title(labels_stages{i});
    grid on; ylim([-80 5]);
    if i <= 3
        xlim([-20 20]);
        xline(-10, 'g--', 'LineWidth', 1); xline(10, 'g--', 'LineWidth', 1);
    else
        xlim([-fs_rf/2/1e6 fs_rf/2/1e6]/2);
    end
end

sgtitle('信号频谱演变全过程');

%% =========================================================================
% 第15步：总结输出
% =========================================================================
fprintf('========== 802.11a 信号调制全流程总结 ==========\n\n');
fprintf('┌─────────────────────────────────────────────────────────────────┐\n');
fprintf('│ 步骤 │         操作            │              说明               │\n');
fprintf('├─────────────────────────────────────────────────────────────────┤\n');
fprintf('│  1   │ 比特生成                │ 随机数据源, 模拟MAC层输出       │\n');
fprintf('│  2   │ 扰码 (Scrambling)       │ 消除长连0/1, 频谱平坦化        │\n');
fprintf('│  3   │ 卷积编码 (FEC)          │ K=7,R=1/2, 前向纠错             │\n');
fprintf('│  4   │ 交织 (Interleaving)     │ 分散突发错误, 提升译码性能     │\n');
fprintf('│  5   │ 星座映射                │ %s Gray编码                    │\n', mod_type);
fprintf('│  6   │ 导频 + 子载波映射       │ 48数据+4导频→64子载波          │\n');
fprintf('│  7   │ OFDM调制 (IFFT)         │ 64点IFFT, 频域→时域            │\n');
fprintf('│  8   │ 添加CP (Cyclic Prefix) │ 16点CP, 对抗多径, 保持正交      │\n');
fprintf('│  9   │ 符号加窗 (Windowing)    │ 升余弦窗, 减少带外发射         │\n');
fprintf('│  10  │ 脉冲成形滤波 ★重点★    │ 升余弦 vs 矩形, 带宽vsISI权衡  │\n');
fprintf('│  11  │ IQ调制 (上变频)         │ 基带→RF载波                     │\n');
fprintf('│  12  │ DAC + 重构滤波          │ 量化+ZOH+抗镜像LPF, 数字→模拟  │\n');
fprintf('└─────────────────────────────────────────────────────────────────┘\n\n');

fprintf('========== 升余弦 vs 矩形滤波器 核心结论 ==========\n\n');
fprintf('  指标          │  升余弦 (β=%.1f)   │  矩形 (ZOH)       │  评价\n', beta);
fprintf('  ─────────────┼───────────────────┼───────────────────┼──────────\n');
fprintf('  带外衰减      │  快 (滚降可控)     │  慢 (sinc包络)    │  升余弦更优\n');
fprintf('  邻道干扰      │  低                │  高               │  升余弦更优\n');
fprintf('  带宽占用      │  (1+β)·BW/2       │  理论上无限       │  升余弦可控\n');
fprintf('  ISI (采样点)  │  零 (满足Nyquist)  │  有ISI            │  升余弦更优\n');
fprintf('  实现复杂度    │  较高 (FIR滤波)    │  极低 (保持)      │  矩形更简单\n');
fprintf('  时域波形      │  平滑连续          │  阶梯状           │  升余弦更优\n');
fprintf('  PAPR影响      │  略有增加          │  几乎不影响       │  矩形更优\n');
fprintf('\n  ★ WiFi 802.11 实际做法:\n');
fprintf('    由于 OFDM 本身子载波正交性由矩形窗保证,\n');
fprintf('    802.11a 使用矩形窗 + 少量加窗 (符号边界平滑),\n');
fprintf('    而非对每个采样点做升余弦滤波。\n');
fprintf('    带宽控制主要通过子载波保护带和频谱模板实现。\n\n');

fprintf('所有图像已展示完毕。\n');
fprintf('关键图像列表:\n');
fprintf('  1. 原始比特序列与统计\n');
fprintf('  2. 星座图\n');
fprintf('  3. 子载波分配 (时频资源网格)\n');
fprintf('  4. IFFT 输出时域波形\n');
fprintf('  5. 带 CP 的 OFDM 符号\n');
fprintf('  6. 加窗效果 (时域 & 频谱)\n');
fprintf('  7. ★ 滤波器冲激响应 & 频响\n');
fprintf('  8. ★ 滤波后时域波形 & PSD 对比\n');
fprintf('  9. ★ 带外发射抑制对比\n');
fprintf(' 10. ★ 时域细节 (平滑 vs 阶梯)\n');
fprintf(' 11. IQ 调制过程\n');
fprintf(' 12. DAC 量化 & 重构\n');
fprintf(' 13. 信号频谱演变全景\n\n');