# 代码与论文符号对照

适用：雷达观测模型、多车功率分配，论文式(33)、(41)、(65)-(75)。
仍使用五维实数状态 `[theta,d,v,real(beta),imag(beta)]`，对应论文四维复数紧凑模型的实现。
重命名用于对应公式，并未改变功率目标、噪声参数或初始设置。

| 代码变量 | 论文符号及含义 |
|---|---|
| `Hn` | 式(41)的观测雅可比；始终保存未白化的值 |
| `QmDiag` | 式(33)的Qm在实数观测表示下的对角元素；完整矩阵是diag(QmDiag) |
| `QmTildeDiag` | 功率设为1时得到的对角向量；式(65)的QmTilde=diag(QmTildeDiag) |
| `Hwhite` | 辅助量QmTilde^(-1/2)*Hn；不再覆盖Hn |
| `Mpred` | 式(42)的Mn|n-1，在当前车上等于Ppred{k} |
| `A` | 严格对应式(66)：Hn'*QmTilde^(-1)*Hn=Hwhite'*Hwhite |
| `B` | 严格对应式(66)：Mpred^(-1) |
| `L` | Cholesky下三角因子，Mpred=L*L' |
| `BInvHalf` | 式(67)-(70)中Bhalf因子的逆，代码选择L' |
| `Abar` | 式(69)待分解矩阵：BInvHalf*A*BInvHalf'；不再命名为A |
| `U, Lambda` | 式(69)的特征向量及特征值矩阵 |
| `lambda(:,k)` | 第k辆车的Lambda对角元素，式(71)的lambda_i |
| `Btilde` | 式(70)：BInvHalf'*U |
| `pcrbWeights(:,k)` | 式(73)：abs(Btilde(1,:)).^2+abs(Btilde(2,:)).^2 |

## 计算顺序

```matlab
[~,Hn,QmTildeDiag] = radar_measurement_model(pred{k},pred{k}.theta,unit);
valid = isfinite(QmTildeDiag) & QmTildeDiag>0;
Hn = Hn(valid,:);
QmTildeDiag = QmTildeDiag(valid);
Hwhite = bsxfun(@rdivide,Hn,sqrt(QmTildeDiag));

A = Hwhite'*Hwhite;            % 式66的A
Mpred = Ppred{k};
L = chol(Mpred,'lower');
B = L'\(L\eye(5));            % 式66的B
BInvHalf = L';
Abar = (Hwhite*BInvHalf')'*(Hwhite*BInvHalf'); % 式69的矩阵
[U,Lambda] = eig((Abar+Abar')/2);
Btilde = BInvHalf'*U;           % 式70
```

其中unit.txPower=1。任意候选p>0时，式65给出Qm=QmTilde/p；
不使用容易与论文和速率Rn混淆的R(p)记号。
代码中带Diag后缀的变量是列向量，不是协方差矩阵。

## Cholesky与论文平方根约定

采用论文B=Bhalf*Bhalf'的因子约定，选Bhalf=L'^(-1)，
于是BInvHalf=Bhalf^(-1)=L'，BInvHalf'=L。
该因子不是对B逐元素开方，也不强制为对称矩阵平方根。
不同合法因子会改变中间矩阵的坐标表示，但不会改变最终C(p)。

```text
J(p)=p*A+B
C(p)=J(p)^(-1)
    =L*(I+p*Abar)^(-1)*L'
    =Btilde*diag(1./(1+p*lambda))*Btilde'
```

目标为C(1,1)+C(2,2)，即sum_i pcrbWeights(i,k)/(1+p_k*lambda(i,k))。
角度仍以弧度进入优化目标，绘图时才转为度。

## 接口和检查

原入口和调用参数顺序不变；`radar_measurement_model`的输出名称变为
`[h,Hn,QmDiag]`，MATLAB仍按位置接收输出。
原诊断字段allocationEigenvalues/allocationWeights保留，便于继续读取旧数据。
captureAllocation=true时额外保存paperA、paperB，大小为5×5×K×N。
`verify_figures5_11`检查式66-73中矩阵求逆形式与谱分解形式的一致性。

已用固定随机种子核对修改前后两种SNR、两种分配方法的短轨迹；
功率、速率、后验方差、特征值和目标权重完全一致。
这项符号整理不解决原图7-9已有的复现差异。
