# Robust $H_\infty$ Controller Based on Variable Gain Linear Parameter Varying and Pole Assignment of Nonholonomic Mobile Robot Trajectory Tracking

**GUO Haifeng¹, LU Ningbo¹**  
¹ College of Automation and Electrical Engineering, Shenyang Ligong University, Shenyang 110159  
*E-mail: ghf_1970@163.com*

---

**Abstract:** A trajectory tracking controller is presented with pole assignment based on robust $H_\infty$ linear parameter-varying for nonholonomic mobile robot because of it's dynamic uncertainty. This dynamic equation of robot trajectory tracking is obtained by Euler-Lagrange method, which is transformed into linear parameter-varying plant with convex polyhedron structure by the variable gain linear parameter varying and convex decomposition technique. Based on robust control theory and linear matrix inequality theory, the state feedback controller at each vertex of the convex polyhedron is designed. Then, linear parameter varying controller is obtained by using each vertex controller. Simulation results show that robot manipulators have good tracking performance for the joint position change.

**Key Words:** nonholonomic mobile robot, trajectory tracking, robust $H_\infty$ control, variable gain linear parameter varying, pole assignment, linear matrix inequality

---

## 1. INTRODUCTION

Mobile robot has been widely research in recent years, because of wide application future in the field of deep space exploration, security and search, agriculture and military affairs. In the theory of mobile robot trajectory tracking, we commonly assume that there is only pure rolling between wheels and ground which this assumption turn mobile robot into a typical MIMO non-holonomic system. In engineering, there are many uncertainties in trajectory tracking control problem of mobile robot, such as the mass and inertia uncertainty result from load changing, structure parameter uncertainty and external disturbance which it makes mobile platform to be a class of highly nonlinear, strong coupling, underactuated and time varying system that it is difficult to find a common and useful method to control. Recently, these control methods include adaptive control, sliding mode varying structure control, fuzzy control and neural network control. Although these methods have good performance, there are many limitations, e.g. adaptive control possesses fixed structure and varying parameters favourable adaptability, but cannot deal with non-structural uncertainty. Robust $H_\infty$ theory has advantage over other methods to deal with this complex uncertain nonholonomic mobile robot system with external disturbance and internal parameter perturbation. Nonlinear system control problem can be always transformed to varying-gain control, and has been applied in field of aerospace. The essential is to design local controller firstly, then to synthesize the global controller based on the first step. In recent years, varying-gain control has a great progress because of the development of robust control, moreover Linear parameter varying (LPV) has been already applied.

In this paper, robust $H_\infty$ controller will be designed to make the robot track the ideal trajectory based on nonlinear dynamic model under external disturbance and internal parameter perturbation. The main work includes: 
1. to build the dynamic model according to Euler-Lagrange equation. 
2. to ascertain the move range, then to transform this model into LPV model by using convex decomposition technique. 
3. according to robust control theory and LMI theory, to design varying-gain controller on each point, then to synthesize the global varying-gain controller. 
4. simulation shows that this algorithm has good performance for nonholonomic mobile robot trajectory tracking problem.

---

## 2. MODEL OF NONHOLONOMIC MOBILE ROBOT

> **[Fig. 1: Structure of nonholonomic mobile robot]**  
> *Diagrama mostrando a plataforma móvel no plano $(x, y)$ com ângulo de orientação $\theta$, centro de massa/eixo das rodas em $G$, ponto de referência em $F$ a uma distância $d$ de $G$, largura entre rodas $2L$ e diâmetro das rodas $2r$.*

As Fig. 1 shows, nonholonomic mobile robot contains one front castor wheel and two driving wheels actuated by two DC motors separately, so the platform can move directly or make a turn. Generalized coordinate of point $F$ (concerned point) is $q = [x, y, \theta]^T$, two driving wheels have same radius $r$ and distance of the two wheels is $2L$, $G$ is the middle point of axis between two driving wheels, $\tau_l$ and $\tau_r$ denote the torque of left and right wheel, coordinate of $G$ and $F$ are $(x_G, y_G)$ and $(x_F, y_F)$ separately. $d$ denotes the distance of $G$ and $F$.

### 2.1 Kinematic Model Of Mobile Robot

According to the structure of robot described by Fig. 1, we can get the equation between $F$ and $G$:

$$\begin{cases} x_F = x_G + d\cos\theta \\ y_F = y_G + d\sin\theta \end{cases} \tag{1}$$

Furthermore, the velocity equation between $F$ and $G$ can be obtained:

$$\begin{cases} \dot{x}_F = \dot{x}_G - d\dot{\theta}\sin\theta \\ \dot{y}_F = \dot{y}_G + d\dot{\theta}\cos\theta \end{cases} \tag{2}$$

We assume that the platform moves at low speed, and there is only rolling between driving wheels. The constraint equation of $F$ is:

$$\dot{x}_F\sin\theta - \dot{y}_F\cos\theta + d\dot{\theta} = 0 \tag{3}$$

It is written as matrix form as follow:

$$A^T(q)\dot{q} = 0 \tag{4}$$

where, $A^T(q) = \begin{bmatrix} \sin\theta & -\cos\theta & d \end{bmatrix}$ and $\dot{q} = \begin{bmatrix} \dot{x}_F & \dot{y}_F & \dot{\theta} \end{bmatrix}^T$.

According to [2], kinematic equation between velocity of $F$, angular velocity and the speed of two wheels can be obtained:

$$\begin{bmatrix} \dot{x}_F \\ \dot{y}_F \\ \dot{\theta} \end{bmatrix} = \begin{bmatrix} \frac{r}{2}\cos\theta + \frac{dr}{2L}\sin\theta & \frac{r}{2}\cos\theta - \frac{dr}{2L}\sin\theta \\ \frac{r}{2}\sin\theta - \frac{dr}{2L}\cos\theta & \frac{r}{2}\sin\theta + \frac{dr}{2L}\cos\theta \\ -\frac{r}{2L} & \frac{r}{2L} \end{bmatrix} \begin{bmatrix} v_l \\ v_r \end{bmatrix} \tag{5}$$

Where, $v_l$, $v_r$ denote the speed of left and right wheels separately. So we can get the equation between speed of $F$ and the speed of two wheels, as well as Jacobian matrix:

$$\begin{bmatrix} \dot{x}_F \\ \dot{y}_F \end{bmatrix} = J \begin{bmatrix} v_l \\ v_r \end{bmatrix} \tag{6}$$

where:

$$J = \begin{bmatrix} \frac{r}{2}\cos\theta + \frac{dr}{2L}\sin\theta & \frac{r}{2}\cos\theta - \frac{dr}{2L}\sin\theta \\ \frac{r}{2}\sin\theta - \frac{dr}{2L}\cos\theta & \frac{r}{2}\sin\theta + \frac{dr}{2L}\cos\theta \end{bmatrix} \tag{7}$$

Equation (6) can be written as the following form:

$$\dot{x} = JV$$

$\dot{x} = [\dot{x}_F, \dot{y}_F]^T$, $V = [v_l, v_r]^T$, the Jacobian matrix $J$ reflects the velocity relationship between two wheels and point $F$.

### 2.2 Dynamic Model Of Mobile Robot

We cannot get the dynamic model of nonholonomic mobile robot by directly using Lagrange equation. Commonly, nonholonomic mobile robot has $n$ generalized coordinates and subjects to $m$ constrains, so we can get the dynamic equation by the corrected Lagrange equation:

$$M(q)\ddot{q} + V(q,\dot{q})\dot{q} = B(q)\tau + A(q)\lambda \tag{8}$$

Where, $M(q) \in \mathbb{R}^{n\times n}$ is a positive definite symmetrical matrix of inertia, $V(q,\dot{q}) \in \mathbb{R}^{n\times n}$ is centripetal force matrix and Coriolis forces matrix. $B(q) \in \mathbb{R}^{n\times r}$ is an input transform matrix, $\tau \in \mathbb{R}^{r\times 1}$ is input vector, $A(q) \in \mathbb{R}^{n\times m}$ is a matrix related to constrains, $\lambda \in \mathbb{R}^{m\times 1}$ is constrain force.

Via the above description, we get the robot dynamic model:

$$M(q)\ddot{q} + V(q,\dot{q})\dot{q} = B(q)\tau + A(q)\lambda \tag{9}$$

Where:

$$M(q) = \begin{bmatrix} m & 0 & md\sin\theta \\ 0 & m & -md\cos\theta \\ md\sin\theta & -md\cos\theta & md^2 + J_0 \end{bmatrix}; \quad V(q,\dot{q}) = \begin{bmatrix} 0 & 0 & md\dot{\theta}\cos\theta \\ 0 & 0 & md\dot{\theta}\sin\theta \\ 0 & 0 & 0 \end{bmatrix}; \quad B(q) = \frac{1}{r} \begin{bmatrix} \cos\theta & \cos\theta \\ \sin\theta & \sin\theta \\ -L & L \end{bmatrix}$$

According to (3) and (4), $\dot{q}$ is in the null space of $A^T(q)$, so there exists a velocity vector $v(t)$ subjects to:

$$\dot{q} = S(q)v(t) \tag{10}$$

Matrix $S(q)$ contains the base vector of the null space of $A^T(q)$, it is extremely important to choose the base vector, here, we choose the speed of left and right wheels, so $S(q)$ is chosen as follow:

$$S(q) = \begin{bmatrix} \frac{r}{2}\cos\theta + \frac{dr}{2L}\sin\theta & \frac{r}{2}\cos\theta - \frac{dr}{2L}\sin\theta \\ \frac{r}{2}\sin\theta - \frac{dr}{2L}\cos\theta & \frac{r}{2}\sin\theta + \frac{dr}{2L}\cos\theta \\ -\frac{r}{2L} & \frac{r}{2L} \end{bmatrix} \tag{11}$$

Differentiating (10), we obtain:

$$\ddot{q} = \dot{S}(q)v + S(q)\dot{v} \tag{12}$$

Bringing (12) to (9) and left multiply $S^T(q)$ simultaneously, we get:

$$M_1\dot{v} + V_1 v = B_1\tau \tag{13}$$

where:

$$M_1 = S^T M S = \begin{bmatrix} \frac{mr^2}{4} + \frac{J_0 r^2}{4L^2} & \frac{mr^2}{4} - \frac{J_0 r^2}{4L^2} \\ \frac{mr^2}{4} - \frac{J_0 r^2}{4L^2} & \frac{mr^2}{4} + \frac{J_0 r^2}{4L^2} \end{bmatrix}$$

$$V_1 = S^T M \dot{S} + S^T V S = O_{2\times 2}; \quad B_1 = S^T B = I_{2\times 2}$$

So equation (13) is written as follows:

$$M_1\dot{v} = \tau \tag{14}$$

Bringing (6) to (14), we can get the equation about $F$:

$$M_2\ddot{q}_1 + V_2\dot{q}_1 = \tau \tag{15}$$

where, $M_2 = M_1 J^{-1}$, $V_2 = -M_1 J^{-1}\dot{J}J^{-1}$, $q_1 = [x_F, y_F]^T$.

Equation (15) is a parameter-dependent system since $M_2, V_2$ in equation (15) depend on $\theta$, as a result, it is suitable for designing the controller.

### 2.3 The LPV Model Of Mobile Robot

We aim at developing a controller so that the point $F$ of mobile robot is able to track the reference trajectory based on (15):

$$\tau = u + M_2\ddot{q}_{1d} + V_2\dot{q}_{1d} \tag{16}$$

Bringing (16) into (15), the equation is obtained:

$$M_2\ddot{e} + V_2\dot{e} = u \tag{17}$$

where:

$$e = \begin{bmatrix} x - x_F \\ y - y_F \end{bmatrix}, \quad \dot{e} = \begin{bmatrix} \dot{x} - \dot{x}_F \\ \dot{y} - \dot{y}_F \end{bmatrix}$$

State variables are chosen as follow:

$$x_1 = e = \begin{bmatrix} x - x_F \\ y - y_F \end{bmatrix}, \quad x_2 = \dot{e} + e = \begin{bmatrix} \dot{x} - \dot{x}_F + x - x_F \\ \dot{y} - \dot{y}_F + y - y_F \end{bmatrix}$$

According to $x_1$ and $x_2$, the state equation is:

$$\dot{x} = A(\theta)x + B(\theta)u \tag{18}$$

In which:

$$A(\theta) = \begin{bmatrix} -I & I \\ \dot{J}J^{-1} - I & -\dot{J}J^{-1} + I \end{bmatrix}, \quad B(\theta) = \begin{bmatrix} 0 \\ J M_1^{-1} \end{bmatrix}$$

Based on [9], since matrix $A, B$ depend on $\theta$ that the range is $0 \le \theta \le 2\pi$, we choose $0$ and $2\pi$ as vertex and deal with (18) by LPV method, result is as follow:

$$\dot{x} = \left[\sum_{i=1}^{2}\rho_i(q)A(\varphi_{mi})\right]x + \left[\sum_{i=1}^{2}\rho_i(q)B(\varphi_{mi})\right]u \tag{19}$$

In which, $\rho_1 + \rho_2 = 1$:

$$\rho_1(\theta) = \frac{(\theta_{\max} - \theta)}{(\theta_{\max} - \theta_{\min})}, \quad \rho_2(\theta) = \frac{(\theta - \theta_{\min})}{(\theta_{\max} - \theta_{\min})}$$

$\theta$ is the angle between $x_c$ and $X$, it can be obtained via velocity of the platform, namely:

$$\theta = \arctan\frac{\dot{y}}{\dot{x}}$$

so $\theta$ and $\rho_i (i=1,2)$ are computed online.

---

## 3. DESIGNING LPV ROBUST $H_\infty$ CONTROLLER

Firstly, the definition of LMI region is given.

**Definition 1:** For complex plane area $D$, if there exist matrix $L^T = L \in \mathbb{R}^{m\times m}$ and $M \in \mathbb{R}^{m\times m}$ satisfy the following condition:

$$D = \{s \in \mathbb{C} : f_D(z) < 0\}$$

$$f_D(z) = L + sM + \bar{s}M^T$$

then, $D$ is a LMI region depends on eigenfunction $f_D(z)$, in which $f_D(z)$ is a Hermitian matrix. Actually, LMI region is a feasible solution region of a LMI.

For any LMI region $D$, we design a controller that satisfied pole placement condition at each vertex of LPV model:

$$K = \rho_1(\theta)K_1 + \rho_2(\theta)K_2 \tag{20}$$

LPV model degrades into LTI model at each vertex:

$$\begin{cases} \dot{x} = Ax + B_1 w + B_2 u \\ z = C_1 x \end{cases} \tag{21}$$

In which, $w$ is external disturbance, here we define it as reference trajectory, $z$ is error output, our target is to make robot to track reference trajectory, namely, under the input $w$, $z$ has $H_\infty$ performance.

For (21), a state feedback controller is designed as follow:

$$u = Kx \tag{22}$$

Bringing (22) to (21), the closed loop control system is obtained:

$$\begin{cases} \dot{x} = (A + B_2 K)x + B_1 w \\ z = C_1 x \end{cases} \tag{23}$$

So closed loop transfer function of (23) is:

$$T_{wz} = (sI - A - B_2 K)^{-1}B_1 \tag{24}$$

Our aim is to design a state feedback controller (22) satisfies two conditions as follow:
* The closed loop poles are placed into certain area.
* Make sure $H_\infty$ performance of closed-loop system, $\|T_{wz}\|_\infty < \gamma$, in which $\gamma$ is a given constant.

In order to obtain satisfying performance, here we place the poles at $\alpha = 2$, this work can guarantee the rate of decay, $X_D$ is a positive definite matrix, we can get a LMI based on eigenfunction:

$$(A + B_2 K)X_D + X_D(A + B_2 K)^T + 2\alpha X_D < 0 \tag{25}$$

**Bounded real lemma:** Assuming $\gamma > 0$, controller (22) satisfies the conditions as follow:
* Closed loop system is internal stability
* $\|T_{wz}\|_\infty = \|(sI - A - B_2 K)^{-1}B_1\|_\infty < \gamma$

if and only if $\exists X_\infty = X_\infty^T > 0$ and matrix $W$ satisfy:

$$\begin{bmatrix} AX + B_2 W + (AX + B_2 W)^T & B_1 & X^T C_1^T \\ B_1^T & -\gamma I & 0 \\ C_1 X & 0 & -\gamma I \end{bmatrix} < 0 \tag{26}$$

**Theorem:** For (21), given $\gamma > 0$, $\exists X^T = X > 0$ and matrix $W = KX$ satisfy the following constrain condition:

$$\begin{bmatrix} AX + B_2 W + (AX + B_2 W)^T & B_1 & X^T C_1^T \\ B_1^T & -\gamma I & 0 \\ C_1 X & 0 & -\gamma I \end{bmatrix} < 0$$

$$\text{s.t.} \quad (A + B_2 K)X + X(A + B_2 K)^T + 2\alpha X < 0 \tag{27}$$

If $X^*$ and $W^*$ are feasible solutions of the above inequality, then the state feedback controller is $u = W^*(X^*)^{-1}x$. This controller can not only guarantee $H_\infty$ performance but also place the poles at certain area. `feasp` command can be used to solve the LMI.

According to the above description, we can obtain the controller of any $\theta$ based on (20) and local controllers on each vertex.

---

## 4. SIMULATION

We use Simulink in Matlab to testify the controller based on the above description, simulation modules are made by S-function that Simulink provides, including reference trajectory module, controller module and plant module. The reference trajectory module, the equation is $x_d = \cos(t)$ and $y_d = \sin(t)$, is made by Matlab language. The controller is $\tau = u + M_2\ddot{q}_{1d} + V_2\dot{q}_{1d}$, the plant is dynamic equation built by Lagrange equation, simulation interface is as follow.

> **[Fig. 2: Main interface]**  
> *Diagrama de blocos no Simulink contendo o subsistema de trajetória de referência (`Subsystem`), o controlador (`robotcontroller`), o modelo dinâmico do robô (`robotmodel`), funções de transferência/transformação (`transfun`) e blocos derivativos (`Derivative`).*

Figure 2 is the simulation diagram of the system. Due to the complexity of the system, the reference trajectory, reference speed, and acceleration of the input section are packaged into subsystems. Then, the reference trajectory and the feedback value of the actual trajectory are input into the controller. The controller calculates the corresponding output torque and acts on the mathematical model of the mobile robot. Because the mobile robot is a non-complete constraint, it is transformed accordingly. It also requires the actual trajectory of the feedback value, and the actual speed and acceleration through the differential module.

> **[Fig. 3: Subsystem interface]**  
> *Diagrama interno do subsistema de geração de trajetória (`dirVelocity`), calculando derivadas de primeira e segunda ordem para $x_d$ e $y_d$.*

Figure 3 is the subsystem module. Subsystem module is mainly used to process reference trajectories, reference speed and acceleration. The desired trajectory is predefined, programmed as a separate module, and the desired velocity and acceleration can be obtained by adding a derivative module. This provides a reference for the movement of mobile robots.

Relevant parameters are shown in Table 1.

**Table 1: Parameters of mobile robot**

| Parameters | Symbol | Value |
| :--- | :---: | :---: |
| Robot mass / $\text{kg}$ | $m$ | $8$ |
| Driving wheels radius / $\text{m}$ | $r$ | $0.019$ |
| Robot width / $\text{m}$ | $2L$ | $0.75$ |
| Distance between $F$ and $G$ / $\text{m}$ | $d$ | $0.037$ |
| Robot inertia / $\text{kg}\cdot\text{m}^2$ | $J_0$ | $0.015$ |

In this case, planning parameter $\theta$ is that the range is from $0$ to $2\pi$. The closed loop poles are located $\alpha = 2$, namely on the left of $-2$. Here we order $\dot{\theta} = 1$, the global optimal value $\gamma = 0.2039$ is computed by Matlab LMI Control Toolbox, states feedback gain matrix at each vertex is as follow:

$$K_1 = \begin{bmatrix} -13.8323 & 10.4882 & -2.6317 & 2.1816 \\ -2.5738 & -21.7760 & -0.7221 & -4.0838 \end{bmatrix}$$

$$K_2 = \begin{bmatrix} -611.7131 & 604.7814 & -160.4825 & 209.8870 \\ -439.3098 & -705.9272 & -156.5334 & -217.6791 \end{bmatrix}$$

and the relevant poles are:

$$(-3.8535 \pm 3.5438i), \quad (-2.8004 \pm 0.8134i)$$

According to $K_1$ and $K_2$, the global LPV variable gain matrix is obtained based on (20) by calculating $\rho_i (i=1,2)$ and $\theta$:

$$K = \rho_1(q)K_1 + \rho_2(q)K_2, \quad \text{and} \quad \rho_1 + \rho_2 = 1$$

So the variable gain controller is $u = Kx$.

In this simulation, the reference trajectory is $x_d = \cos(t)$, $y_d = \sin(t)$, the actual trajectory is as follow under this proposed controller.

> **[Fig. 4: Reference trajectory curve]**  
> *Gráfico da posição de referência ao longo do tempo ($0$ a $7\,\text{s}$), mostrando a curva cossenoidal em vermelho ($x$) e senoidal em azul ($y$).*

Figure 4 is the reference trajectory given in this paper. The reference trajectory is a circular trajectory, used to test the mobile robot input tracking situation. By comparing the input and output to determine the mobile robot tracking performance, where the red line is the reference track in the $x$ direction and the blue line is the reference track in the $y$ direction.

> **[Fig. 5: Actual trajectory curve]**  
> *Gráfico da trajetória real executada pelo robô ao longo do tempo ($0$ a $7\,\text{s}$), convergindo rapidamente para as curvas de referência.*

Figure 5 shows the actual trajectory of the mobile robot in the case of a reference trajectory. The blue line in the figure is the $x$-direction trajectory and the red line is the $y$-direction trajectory. It can be seen from the comparison of Fig. 4 and Fig. 5 that although the starting points are the same one, under the action of the controller, the trajectories in $x$-direction and $y$-direction can be rapidly approached to the reference trajectory, which proves that this controller has good tracking.

> **[Fig. 6: Control torque curve]**  
> *Gráfico do torque de controle aplicado às rodas ao longo do tempo ($0$ a $7\,\text{s}$).*

Fig. 6 shows the output of the control torque calculated from the control rate under the input of the reference trajectory and the actual trajectory of the mobile robot.

> **[Fig. 7: Trajectory tracking curve]**  
> *Gráfico no plano cartesiano $(x, y)$ mostrando o robô partindo de $(2, 2)$ (curva vermelha) e convergindo para a trajetória circular de referência (curva azul).*

Fig. 7 depicts that the actual trajectory of robot coincide with the reference trajectory, which the red line is actual curve and the blue one is reference curve. This simulation result shows that this control method has good tracking performance for the changing of robot position.

Figures 5, 6 and 7 depict the performance of the mobile robot, respectively, under this control law. Mobile robots have better performance for tracking reference trajectories. To meet the tracking needs.

---

## 5. CONCLUSION

There are dynamic uncertain and external disturbance, which make the model time-varying, strong-coupling and nonlinear. This paper presents gain-varying LPV robust $H_\infty$ control method to design robot trajectory tracking controller. The substance is to transform this model to LPV model by using matrix transform and the convex decomposition technique under the external disturbance and internal parameter changing. Then according to robust control theory and LMI theory, the controllers at each vertex are designed, finally, we use the controllers at each vertex to synthesize the global controller. The result indicates that robot has good tracking performance for position changing.

---

## REFERENCES

1. D. Z. Cheng, Controllability of switched bilinear systems, *IEEE Trans. on Automatic Control*, Vol.50, No.4, 511-515, 2005.
2. D. Z. Cheng, *Matrix and Polynomial Approach to Dynamic Control Systems*, Science Press, Beijing, China, 2002.
3. D. Z. Cheng, On logic-based intelligent systems, *Proceedings of 5th International Conference on Control and Automation*, 71-76, 2005.
4. Wu Xinsheng, Ren Huaying. Optimal Fuzzy Control for Trajectory Tracking of Nonholonomic Mobile[J]. *Journal of South China University of Technology(Science)*, 2004, 03: 44-49.
5. Das T, Kar I N. Design and implementation of an adaptive fuzzy logic-based controller for wheeled mobile robots[J]. *IEEE Transactions on Control Systems Technology*, 2006, 14(3): 501-510.
6. Lih-Chang Lin, Hao-Yin Shih. Modeling and Adaptive Control of an Omni-Wheeled Robot[J]. *Intelligent Control and Automation*, 2013, 4: 166-179.
7. Wu Jing, Chen Gang, Meng Jing. Trajectory Tracking of Mobile Robot Based on Predictive Control over Noncontinuous Sections[J]. *Computer Measurement & Control*, 2016, 10: 74-78.
8. Zheng Weiyong, Li Yanwei. Mobile robot trajectory tracking control based on feedforward-feedback[J]. *Computer Engineering & Design*, 2017, 02: 539-543.
9. Kang Shengzheng, Wu Hongtao. Research on Fuzzy Adaptive Sliding Mode Control of Mobile Robot[J]. *Machine Design and Manufacturing Engineering*, 2017, 03: 70-75.
10. Ye Jinhua, Wu Haibin. Uniform Adaptive $H_\infty$ Neural Network Control for Wheeled Mobile Robot[J]. *China Mechanical Engineering*, 2017, 02: 150-155.
11. Pascal Gahinet, Pierre Apkarian. A linear matrix inequality approach to $H_\infty$ control [J]. *Robust and Nonlinear Control*, 1994, 04: 421-448.
12. Yu Zhongwei, Chen Huitang, Wang Yuejuan. Robust LPV Robust $H_\infty$ Controller Design Based on LMI Approach[J]. *Control and Decision*, 2001, 16(2): 146-150.
13. P Gahinet, P Apkarian. A linear matrix inequality approach to $H_\infty$ control [J]. *Int J Robust Nonlinear Control*, 1994, 4(3): 421-448.
14. Ding Liang, Gao Haibo, Deng Zongquan, LI Yuankai, Liu Guangjun, Yang Huaiguang, Yu Haitao. Three-layer intelligence of planetary exploration wheeled mobile robots: Robint, virtint, and humint[J]. *Science China(Technological Sciences)*, 2015, 58(08): 1299-1317.
15. O.A.Ani, Xu He, Xue Kai, Liu Shaogang, Zhang Zhenyu. Analytical modeling and multi-objective optimization(MOO) of slippage for wheeled mobile robot(WMR) in rough terrain[J]. *Journal of Central South University*, 2012, 19(09): 2458-2467.
16. Ozoemena Anthony ANI, He XU, Yi-ping SHEN, Shao-gang LIU, Kai XUE. Modeling and multiobjective optimization of traction performance for autonomous wheeled mobile robot in rough terrain[J]. *Journal of Zhejiang University-Science C(Computers & Electronics)*, 2013, 14(01): 11-29.
17. Li Mingyang. Design of Two-wheeled Mobile Control Robot with Holographic Projection [J]. *New Industrialization Strategy*, 2016, 6(08): 54-64.
18. Jiang Yilang, Jiang Tao, Jia Hongjie, Dong Chaoyu. A novel LMI criterion for power system stability with multiple time-delays[J]. *Science China(Technological Sciences)*, 2014, 57(07): 1392-1400.
19. Kamel Mohamed, Mohammed Chadli, Mohamed Chaabane. Unknown Inputs Observer for a Class of Nonlinear Uncertain Systems: An LMI Approach[J]. *International Journal of Automation & Computing*, 2012, 9(03): 331-336.
20. Keke Shi, Chuang Liu, Feng Wang, Zhaowei Sun. Mixed $H_2/H_\infty$ State Feedback Attitude Control of Microsatellite Based on Extended LMI Method [J]. *Journal of Harbin Institute of Technology*, 2016, 23(05): 15-22.
21. Fuzzy $H_\infty$ Filter Design for a Class of Nonlinear Systems with Time Delays via LMI[J]. *Acta Automatica Sinica*, 2005, (03): 64-71.
22. Huang Xianlin, Zhang Chun, Lu Hongqian, Yin Hang. An LMI-based decoupling control for electromagnetic formation flight[J]. *Chinese Journal of Aeronautics*, 2015, 28(02): 508-517.