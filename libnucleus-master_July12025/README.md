# MBPT

## 编译

在项目的根目录下
```bash
# 新建文件夹用于保存编译文件
mkdir build
# 运行编译脚本
./script/make.sh
```
需要比较高版本的cmake和g++编译器。依赖于`boost, gsl`库。

编译会生成好几个程序，`ghf`, `mbpt`, `gmbpt`, `mbpt_argp`, `gmbpt_argp`，以及几个命令行小工具`oslopack`, `ktransit`。

## 运行

- 使用`ini`配置文件运行
```bash
./build/mbpt [work/O16-sd.ini]
```
括号内为可选参数，如果不指定配置文件，则会自动读取`config/mbpt.ini`作为配置文件。（建议指定配置文件，可以通过不同的配置文件同时提交多个任务。）

- 使用脚本运行（目前版本功能不足）
```bash
bash ./script/mbpt.sh
# 或者
sbatch ./script/mbpt.sh
```
相关参数写在`./script/mbpt.sh`脚本里面。`./script/`中的脚本只是一个示例，你可以建一个文件夹比如`work`，可以在`work`里面复制好几份`mbpt.sh`，其中分别使用不同的参数，它们可以同时提交。

## 输入文件

得益于`ini`文件的section功能，我们其实而可以做一个三合一配置文件。`config/`文件夹有一些单独的示例，指示某个程序至少需要那些`key`。

- 输入文件示例：`config/ghf.ini`
```ini
[hamiltonian]
# `oslo`, `me2j`, `minipack`, `ghf`, `dump`
int_format = minipack
# `sp_file` 仅`oslo, ghf` 会读取，但为了代码方便，其他情况也需要该 key 存在
sp_file = /home_data/public/szhang/heff_v2b_n3lo_srg/n3lo_srg1.8_hw16_N12_orb.dat
int_file = /home_data/public/jinshaoliang/2b/n3lo_srg1.8_hw16_N12.minipack
# 你需要的 Emax，注释掉则使用文件中的参数
Emax = 12
# 下面两个仅在`me2j`时需要使用
hbar_omega = 16
# 文件的参数，`Emax`可以小于等于`fEmax`
fEmax = 12


# `me3j`, `no2b`, `boost`, `packno2b`, `none`
# me3j: 可以识别 `.me3j, .me3j.gz` 文件
# no2b: Miyagi程序的输出，可以识别 `.txt, .me3j, .me3j.gz` 文件
# boost: 马师兄程序的输出格式
# packno2b: 我自定义的二进制格式
# none: 不使用三体势
3b_fotmat = packno2b
3b_file = /tns/public/jinshaoliang/3b/em1.8_2.0_hw16_N12_E3max12.no2b
# 你需要的 E3max
E3max = 12
# fEmax, fE3max: 三体力文件的参数，`E3max`可以小于等于`fE3max`
# 可以设置为 `none`，采用前面的 `Emax, E3max`
3b_file_param = 12,12

# 哈密顿量是 A-dependent 的
isotope = O16
lawson_beta = 0.0

# 算符计算暂未验证正确性
[operator]
# 直接读现实核力时，使用此`key`
inner = E2,M1 # or `none`
# 读取其他程序产生的算符时，指定文件
# E2 = E2.dat
# M1 = M1.dat

[ghf]
# `ghf, gamow, gamowhartreefock`: 做Gamow-Hartree-Fock计算
# `hf, hartreefock`: 做Hartree-Fock计算
hf_type = ghf
# 若为 `true`，只计算轨道而不转化哈密顿量，没有输出文件
basis_only = false

# `dump`: 内置的 H.dump(fname) 函数
# `snt`: snt格式
output_type = dump
output_file = result/hf/O16_A16_hw16_N12_E3max12.rdump


[ghf.reference]
# 第一个必须是核素符号，必须填满
# 若填的不对，给出警告并忽略
O16 = 16
# 后面可以写一些轨道，可以不填满
# n(0d5/2) = 2

[ghf.contour]
n(d3/2) = (0.44,-0.17)/10->(0.88,0.0)/10->(4.0,0.0)/10
n(s1/2) = (0.40,-0.2)/10->(0.80,0.0)/10->(4.0,0.0)/10

[mbpt]
# 单独的数字则同时表示 sbox 和 qbox 的阶数
order = 3-3
output_dir = result/temp/

shift1b = -20
shift2b = -40

pade = false

# MBPT 的核芯
core = O16
valence_space = p(@sd),n(@sd)

[gmbpt]

order = Mixed

output_dir = result/temp/

shift1b = -20
shift2b = -40

# GMBPT 的核芯
core = O16
valence_space = p(@sd),n(0d5/2),n(1-19s1/2),n(0-19d3/2)
pole_orbits = p(@sd),n(0d5/2),n(1s1/2),n(11d3/2)
```

- `[ghf]`节只在`ghf`程序被读取

`ghf`程序可以进行Hartree-Fock或Gamow Hartree-Fock计算，并将结果保存为文件。其中的输出文件格式`dump`为本程序自定义二进制文件，并不通用。设置`basis_only = true`，可以仅计算单粒子轨道，适合找pole的工作。

- `[mbpt]`和`[gmbpt]`节分别只在`mbpt`程序被读取

`mbpt`和`gmpt`程序复合了Hartree-Fock步骤和Q-box步骤。你也可以将输入哈密顿量格式设置为`dump`来读取`ghf`的结果，则不需要做Hartree-Fock。输入格式为`ghf`，用于读取张爽师兄Gamow Hartree-Fock程序得到的哈密顿量，也不需做Hartree-Fock。


## 一些参数的说明

### 设置围道

例如
```ini
n(d3/2) = (0.44,-0.17)/10->(0.88,0.0)/10->(4.0,0.0)/10
```
括号内的点表示`k`围道的拐点和终点。后面的`/10`表示对应边上取点个数。起点自然是从原点开始，就不需要写了。

### Hartree-Fock参考态

如示例所述
```ini
[ghf.reference]
# 第一个必须是核素符号，必须填满
# 若填的不对，给出警告并忽略
O16 = 16
# 后面可以写一些轨道，可以不填满
# n(0d5/2) = 2
```
支持分数填充。

### 设置核芯

和 Morten Jensen 程序不同的是，核芯和模型空间不由单粒子基文件的那些标识来决定，而是由配置文件`mbpt.ini`等文件来指定。

可使用核素符号设置核芯，例如`He4, O16, Ca40, O22`，但必须是闭壳核。目前最大支持到`N = Z = 28`，可以自己去`orbit.cpp`里加。

还可以采取核素符号加上附加轨道的方式，比如`C14`核芯：
```ini
core = He4,p(0p3/2),n(0p3/2),n(0p1/2)
```
或者
```ini
core = He4,p(0p3/2),n(@p)
```
关于`n(@p)`的解释见下面。

### 设置模型空间

模型空间可以用轨道和壳的缩写来表示。壳的缩写例如`n(@sd)`表示中子的 sd 壳。目前支持的有
```text
@p    ! p壳：0p3/2,0p1/2
@sd   ! sd壳：0d5/2,1s1/2,0d3/2
@pf   ! pf壳：0f7/2,1p3/2,0f5/2,1p1/2
@pfg  ! pfg壳：0f7/2,1p3/2,0f5/2,1p1/2,0g9/2
@sdpf ! sdpf壳：0d5/2,1s1/2,0d3/2,0f7/2,1p3/2,0f5/2,1p1/2
```
例如，质子 sd 壳，中子 sd 壳加上 `0f7/2` 轨道，可以写为
```ini
model_space = p(@sd),n(@sd),n(0f7/2)
```
需要注意的是，最后输出相互作用的轨道顺序是由`model_space`指定的。壳缩写的顺序规定为传统壳模型的轨道顺序。
