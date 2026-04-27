# 更新日志

- 2024/09
  - 两体和三体核力的截断读取
  - 重构了NO2B核力的读取和使用方式

- 2024/08
  - 三合一配置文件
  - `mbpt_main.cpp`添加`ghf`核力格式
  - 添加Miyagi的NO2B三体力格式支持
  - 修正ktransit的错误
  - 脚步添加运行权限
  - read_me2j可以读取`me2j.gz`文件

- 2024/07
  - 修正oslopack，me2j->Oslo的出现的问题
  - 提供sbox和qbox计算不同阶数的设置
  - me2j输入的`E2max`改为`Emax`
  - 新增isotope解析错误的提示
  - 补充完整hp的三阶图
