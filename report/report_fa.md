### Part A – معادله گرما (شرایط مرزی دیریکله همگن)

مسئله:
[
\frac{\partial u}{\partial t}=\alpha^2\frac{\partial^2 u}{\partial x^2},\quad 0<x<L,\ t>0
]
[
u(0,t)=0,\quad u(L,t)=0,\quad t>0
]
[
u(x,0)=f(x),\quad 0<x<L
]

**روش جداسازی متغیرها:**
فرض می‌کنیم (u(x,t)=X(x)T(t)). با جایگذاری در PDE:
[
X(x)T'(t)=\alpha^2 X''(x)T(t)
]
با تقسیم بر (\alpha^2 X T):
[
\frac{T'}{\alpha^2 T}=\frac{X''}{X}=-\lambda
]
پس دو معادله داریم:
[
X''+\lambda X=0,\qquad T'+\alpha^2\lambda T=0
]

**اعمال شرایط مرزی دیریکله:**
[
X(0)=0,\quad X(L)=0
]
برای داشتن جواب غیر بدیهی باید (\lambda=\left(\frac{n\pi}{L}\right)^2) باشد و:
[
X_n(x)=\sin\left(\frac{n\pi x}{L}\right),\quad n=1,2,\dots
]
و برای (T(t)):
[
T_n(t)=\exp\left(-\alpha^2\left(\frac{n\pi}{L}\right)^2 t\right)
]

پس جواب کلی:
[
u(x,t)=\sum_{n=1}^{\infty} B_n \sin\left(\frac{n\pi x}{L}\right)\exp\left(-\alpha^2\left(\frac{n\pi}{L}\right)^2 t\right)
]
که ضرایب (B_n) از شرط اولیه (u(x,0)=f(x)) به‌دست می‌آیند (در گام بعدی محاسبه می‌شود).


[
u(x,0)=f(x)=\sum_{n=1}^{\infty} B_n \sin\left(\frac{n\pi x}{L}\right)
]
با استفاده از متعامد بودن توابع سینوسی روی بازه ([0,L])، ضرایب سری فوریه به صورت زیر به دست می‌آیند:
[
B_n=\frac{2}{L}\int_0^L f(x)\sin\left(\frac{n\pi x}{L}\right),dx,\qquad n=1,2,\dots
]
در این پروژه ضرایب (B_n) با استفاده از **محاسبات نمادین** در SymPy محاسبه می‌شوند و در صورت سخت بودن انتگرال نمادین (مثلاً برای تابع تکه‌ای)، از **محاسبه عددی** استفاده می‌شود.



### حالت (i):  (f(x)=\sin\left(\frac{\pi x}{L}\right))

در این حالت شرط اولیه دقیقاً با اولین مود سینوسی منطبق است. بنابراین:
[
f(x)=\sin\left(\frac{\pi x}{L}\right)\Rightarrow B_1=1,\quad B_{n\neq 1}=0
]
پس جواب دقیق:
[
u(x,t)=\sin\left(\frac{\pi x}{L}\right)\exp\left(-\alpha^2\left(\frac{\pi}{L}\right)^2 t\right)
]
در ادامه با استفاده از محاسبات نمادین/عددی ضرایب و سپس رسم نمودار (u(x,t)) در زمان‌های خواسته‌شده انجام شد.



### حالت (ii):  (f(x)=x(L-x))

در این حالت شرط اولیه یک تابع چندجمله‌ای است و به صورت سری سینوسی فوریه روی ([0,L]) بسط داده می‌شود:
[
f(x)=\sum_{n=1}^{\infty} B_n \sin\left(\frac{n\pi x}{L}\right),
\qquad
B_n=\frac{2}{L}\int_0^L x(L-x)\sin\left(\frac{n\pi x}{L}\right),dx
]
پس جواب معادله گرما با شرایط مرزی دیریکله:
[
u(x,t)=\sum_{n=1}^{\infty} B_n \sin\left(\frac{n\pi x}{L}\right)\exp\left(-\alpha^2\left(\frac{n\pi}{L}\right)^2 t\right)
]
در ادامه ضرایب (B_n) با SymPy محاسبه و نمودارهای (u(x,t)) در زمان‌های تعیین‌شده رسم شدند.

(بعداً زیر همین بخش، شماره شکل‌ها و توضیح کوتاه اضافه می‌کنیم.)



### حالت (iii): تابع تکه‌ای (پله‌ای)

شرط اولیه به صورت زیر تعریف می‌شود:
[
f(x)=
\begin{cases}
1, & \frac{L}{4} < x < \frac{3L}{4}\
0, & \text{otherwise}
\end{cases}
]
ضرایب سری سینوسی:
[
B_n=\frac{2}{L}\int_0^L f(x)\sin\left(\frac{n\pi x}{L}\right),dx
]
به دلیل تکه‌ای بودن تابع، انتگرال عملاً روی بازه (\left(\frac{L}{4},\frac{3L}{4}\right)) محاسبه می‌شود:
[
B_n=\frac{2}{L}\int_{L/4}^{3L/4}\sin\left(\frac{n\pi x}{L}\right),dx
]
در پیاده‌سازی، ضرایب با SymPy محاسبه می‌شوند و در صورت نیاز از محاسبه عددی استفاده می‌شود. همچنین به دلیل ناپیوستگی شرط اولیه، در مجموع‌های جزئی، پدیده گیبس (نوسان نزدیک نقاط پرش) قابل مشاهده است.


### بررسی همگرایی (مجموع‌های جزئی)

برای بررسی همگرایی سری، مجموع‌های جزئی زیر محاسبه می‌شوند:
[
u_N(x,t)=\sum_{n=1}^{N} B_n \sin\left(\frac{n\pi x}{L}\right)\exp\left(-\alpha^2\left(\frac{n\pi}{L}\right)^2 t\right)
]
در این پروژه برای (N=5,10,20,50) و در دو زمان (t=0.01) و (t=0.5) نمودارها رسم شده‌اند. انتظار می‌رود در زمان بزرگ‌تر (مثلاً (t=0.5)) همگرایی سریع‌تر باشد، زیرا عامل نمایی مؤلفه‌های فرکانس بالا را شدیدتر میرا می‌کند. برای تابع ناپیوسته (حالت iii) نزدیک نقاط پرش نوسان‌های گیبس در (t) کوچک‌تر قابل مشاهده است.


### بیشینه دما و انرژی گرمایی کل

برای بررسی رفتار زمانی جواب، دو کمیت زیر محاسبه می‌شوند:

1. بیشینه دما:
   [
   M(t)=\max_{0\le x\le L} u(x,t)
   ]

2. انرژی (یا گرمای کل):
   [
   E(t)=\int_0^L u(x,t),dx
   ]

در پیاده‌سازی عددی، (u(x,t)) روی یک شبکه ریز از (x) محاسبه می‌شود، سپس (M(t)) با بیشینه‌گیری روی شبکه و (E(t)) با روش ذوزنقه‌ای (Trapezoidal rule) تقریب زده می‌شود. انتظار می‌رود در شرایط دیریکله همگن، با گذشت زمان جواب به صفر میل کند و در نتیجه (M(t)) و (E(t)) نیز کاهش یابند.

(بعداً زیر همین بخش، شکل‌ها و توضیح کیس‌ها را اضافه می‌کنیم.)


### Part A – معادله گرما (شرایط مرزی نئومان همگن / مرز عایق)

مسئله:
[
\frac{\partial u}{\partial t}=\alpha^2\frac{\partial^2 u}{\partial x^2},\quad 0<x<L,\ t>0
]
[
\frac{\partial u}{\partial x}(0,t)=0,\qquad \frac{\partial u}{\partial x}(L,t)=0
]
[
u(x,0)=f(x)
]

**جداسازی متغیرها:**
فرض (u(x,t)=X(x)T(t)). با جایگذاری:
[
X T'=\alpha^2 X'' T \quad\Rightarrow\quad \frac{T'}{\alpha^2 T}=\frac{X''}{X}=-\lambda
]
پس:
[
X''+\lambda X=0,\qquad T'+\alpha^2\lambda T=0
]

**اعمال شرایط مرزی نئومان:**
[
X'(0)=0,\quad X'(L)=0
]
برای جوابهای غیر بدیهی، مقادیر ویژه:
[
\lambda_n=\left(\frac{n\pi}{L}\right)^2,\quad n=0,1,2,\dots
]
و توابع ویژه:
[
X_0(x)=1,\qquad X_n(x)=\cos\left(\frac{n\pi x}{L}\right)\ \ (n\ge 1)
]
برای بخش زمانی:
[
T_0(t)=1,\qquad T_n(t)=\exp\left(-\alpha^2\left(\frac{n\pi}{L}\right)^2 t\right)\ (n\ge 1)
]

بنابراین جواب کلی:
[
u(x,t)=\frac{A_0}{2}+\sum_{n=1}^{\infty} A_n \cos\left(\frac{n\pi x}{L}\right)\exp\left(-\alpha^2\left(\frac{n\pi}{L}\right)^2 t\right)
]
که ضرایب (A_0,A_n) از شرط اولیه تعیین می‌شوند (در گام بعدی).


برای تعیین ضرایب از شرط اولیه (u(x,0)=f(x)) استفاده می‌کنیم:
[
f(x)=\frac{A_0}{2}+\sum_{n=1}^{\infty} A_n \cos\left(\frac{n\pi x}{L}\right)
]
با استفاده از متعامد بودن توابع کسینوسی:
[
A_0=\frac{2}{L}\int_0^L f(x),dx
]
و برای (n\ge 1):
[
A_n=\frac{2}{L}\int_0^L f(x)\cos\left(\frac{n\pi x}{L}\right),dx
]
در پیاده‌سازی، ابتدا محاسبه نمادین با SymPy انجام می‌شود و در صورت نیاز از روش عددی استفاده می‌گردد.


### مسئله نئومان – حالت داده‌شده: (f(x)=1+\cos\left(\frac{2\pi x}{L}\right))

در این بخش شرط اولیه:
[
f(x)=1+\cos\left(\frac{2\pi x}{L}\right)
]
به صورت سری کسینوسی فوریه بسط داده می‌شود:
[
f(x)=\frac{A_0}{2}+\sum_{n=1}^{\infty} A_n \cos\left(\frac{n\pi x}{L}\right)
]
و سپس جواب:
[
u(x,t)=\frac{A_0}{2}+\sum_{n=1}^{\infty} A_n \cos\left(\frac{n\pi x}{L}\right)\exp\left(-\alpha^2\left(\frac{n\pi}{L}\right)^2 t\right)
]
نمودارهای تکامل زمانی (u(x,t)) برای زمان‌های مشخص‌شده رسم شدند.


### مقایسه رفتار در زمان‌های بزرگ (دیریکله در برابر نئومان)

در شرایط مرزی دیریکله همگن، همه مودها دارای ضریب نمایی کاهنده هستند و مود ثابت وجود ندارد؛ بنابراین:
[
\lim_{t\to\infty} u(x,t)=0
]

اما در شرایط مرزی نئومان همگن، مود (n=0) (تابع ثابت) وجود دارد و میرا نمی‌شود. از این رو:
[
u(x,t)=\frac{A_0}{2}+\sum_{n=1}^{\infty} A_n \cos\left(\frac{n\pi x}{L}\right)e^{-\alpha^2(n\pi/L)^2 t}
\Rightarrow
\lim_{t\to\infty} u(x,t)=\frac{A_0}{2}
]
و چون
[
A_0=\frac{2}{L}\int_0^L f(x),dx
]
نتیجه می‌شود:
[
\boxed{\lim_{t\to\infty} u(x,t)=\frac{1}{L}\int_0^L f(x),dx}
]
برای (f(x)=1+\cos(2\pi x/L))، میانگین فضایی برابر 1 است، پس:
[
\boxed{\lim_{t\to\infty} u(x,t)=1}
]



## Part B – معادله موج (نوسان ریسمان با دو سر ثابت)

مسئله:
[
\frac{\partial^2 u}{\partial t^2}=c^2\frac{\partial^2 u}{\partial x^2},\quad 0<x<L,\ t>0
]
[
u(0,t)=0,\quad u(L,t)=0
]
[
u(x,0)=f(x),\qquad u_t(x,0)=g(x)
]

**جداسازی متغیرها:**
فرض (u(x,t)=X(x)T(t)). با جایگذاری:
[
X T'' = c^2 X'' T \Rightarrow \frac{T''}{c^2 T}=\frac{X''}{X}=-\lambda
]
پس:
[
X''+\lambda X=0,\qquad T''+c^2\lambda T=0
]

**شرایط مرزی ثابت (دیریکله):**
[
X(0)=0,\quad X(L)=0
]
بنابراین مقادیر ویژه و توابع ویژه:
[
\lambda_n=\left(\frac{n\pi}{L}\right)^2,\quad X_n(x)=\sin\left(\frac{n\pi x}{L}\right),\quad n=1,2,\dots
]
و برای زمان:
[
T_n(t)=A_n\cos\left(\frac{n\pi c}{L}t\right)+B_n\sin\left(\frac{n\pi c}{L}t\right)
]

پس جواب کلی:
[
u(x,t)=\sum_{n=1}^{\infty}\Bigg[
A_n\cos\left(\frac{n\pi c}{L}t\right)+
B_n\sin\left(\frac{n\pi c}{L}t\right)
\Bigg]\sin\left(\frac{n\pi}{L}x\right)
]
ضرایب (A_n,B_n) از شرایط اولیه (f(x)) و (g(x)) تعیین می‌شوند (گام بعدی).


### تعیین ضرایب (A_n) و (B_n) از شرایط اولیه

از شرط (u(x,0)=f(x)):
[
f(x)=\sum_{n=1}^{\infty} A_n \sin\left(\frac{n\pi x}{L}\right)
\Rightarrow
A_n=\frac{2}{L}\int_0^L f(x)\sin\left(\frac{n\pi x}{L}\right),dx
]

از شرط سرعت اولیه (u_t(x,0)=g(x)) و با تعریف (\omega_n=\frac{n\pi c}{L}):
[
g(x)=\sum_{n=1}^{\infty} B_n\omega_n \sin\left(\frac{n\pi x}{L}\right)
\Rightarrow
B_n=\frac{2}{L\omega_n}\int_0^L g(x)\sin\left(\frac{n\pi x}{L}\right),dx
=\frac{2}{n\pi c}\int_0^L g(x)\sin\left(\frac{n\pi x}{L}\right),dx
]
در این پروژه ضرایب با SymPy محاسبه می‌شوند و در صورت سخت بودن انتگرال نمادین، از محاسبه عددی استفاده می‌شود.



### معادله موج – حالت (i): ریسمان کشیده‌شده (Plucked) با (g(x)=0)

در این حالت، شکل اولیه ریسمان مثلثی است:
[
f(x)=
\begin{cases}
\frac{2x}{L}, & 0\le x \le \frac{L}{2}\
\frac{2(L-x)}{L}, & \frac{L}{2}< x \le L
\end{cases}
,\qquad g(x)=0
]
ضرایب سری از روابط:
[
A_n=\frac{2}{L}\int_0^L f(x)\sin\left(\frac{n\pi x}{L}\right),dx,\qquad
B_n=\frac{2}{n\pi c}\int_0^L g(x)\sin\left(\frac{n\pi x}{L}\right),dx
]
به دست می‌آیند. چون (g(x)=0)، همه ضرایب (B_n=0) می‌شوند و حرکت فقط با جمله‌های کسینوسی زمانی شکل می‌گیرد. برای نمایش تکامل، نمودار (u(x,t)) در زمان‌های (t=0,\ T/4,\ T/2,\ 3T/4,\ T) رسم شده است که (T=\frac{2L}{c}) دوره حرکت است.


### معادله موج – حالت (ii): ریسمان ضربه‌خورده (Struck) با (f(x)=0)

در این حالت:
[
f(x)=0,\qquad g(x)=\sin\left(\frac{\pi x}{L}\right)
]
چون (f(x)=0)، ضرایب (A_n=0) می‌شوند. ضرایب (B_n) از رابطه:
[
B_n=\frac{2}{n\pi c}\int_0^L g(x)\sin\left(\frac{n\pi x}{L}\right),dx
]
محاسبه شده و سپس (u(x,t)) در زمان‌های (t=0,\ T/4,\ T/2,\ 3T/4,\ T) با (T=\frac{2L}{c}) رسم شده است.


### معادله موج – حالت (iii): حرکت کلی

در این حالت:
[
f(x)=\sin\left(\frac{\pi x}{L}\right),\qquad
g(x)=\sin\left(\frac{2\pi x}{L}\right)
]
ضرایب (A_n) از شرط اولیه تغییرمکان و ضرایب (B_n) از شرط اولیه سرعت به دست می‌آیند:
[
A_n=\frac{2}{L}\int_0^L f(x)\sin\left(\frac{n\pi x}{L}\right),dx,\qquad
B_n=\frac{2}{n\pi c}\int_0^L g(x)\sin\left(\frac{n\pi x}{L}\right),dx
]
سپس پاسخ (u(x,t)) در زمان‌های (t=0,\ T/4,\ T/2,\ 3T/4,\ T) با (T=\frac{2L}{c}) رسم شد.


### انرژی مکانیکی و پایستگی انرژی

برای معادله موج با دو سر ثابت، انرژی مکانیکی به صورت زیر تعریف می‌شود:
[
E(t)=\frac12\int_0^L\left[\left(\frac{\partial u}{\partial t}\right)^2 + c^2\left(\frac{\partial u}{\partial x}\right)^2\right]dx
]
در محاسبات عددی، مشتق‌ها با تفاضل محدود و انتگرال با روش ذوزنقه‌ای تقریب زده می‌شود. انتظار تئوری این است که (E(t)) ثابت باشد (پایستگی انرژی). در نتیجه، نمودار (E(t)) باید تقریباً افقی باشد و تغییرات آن تنها ناشی از خطای برش سری و خطای عددی خواهد بود.


## دالامبر (ریسمان بی‌نهایت)

برای معادله موج روی ((-\infty,\infty)):
[
u_{tt}=c^2 u_{xx},\quad -\infty<x<\infty
]
با شرایط اولیه:
[
u(x,0)=f(x),\qquad u_t(x,0)=g(x)
]
فرمول دالامبر:
[
u(x,t)=\frac{f(x-ct)+f(x+ct)}{2}+\frac{1}{2c}\int_{x-ct}^{x+ct} g(s),ds
]
در این پروژه با SymPy به‌صورت نمادین مشتق‌های (u_{tt}) و (u_{xx}) محاسبه شده و نشان داده می‌شود که:
[
u_{tt}-c^2u_{xx}=0
]
بنابراین (u(x,t)) واقعاً جواب معادله موج است.


### انیمیشن موج‌های رونده برای (f(x)=e^{-x^2}) و (g(x)=0)

در این حالت (g(x)=0) و فرمول دالامبر به صورت زیر ساده می‌شود:
[
u(x,t)=\frac{f(x-ct)+f(x+ct)}{2}
]
با انتخاب (f(x)=e^{-x^2})، دو موج گاوسی به صورت متقارن به سمت راست و چپ حرکت می‌کنند. در ادامه با استفاده از Matplotlib انیمیشن تغییرات (u(x,t)) در زمان تولید و ذخیره شد.

