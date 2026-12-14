# Quadratic error for a dimension-free near-diagonal filter

For a normalized triangular weight \(w\) of halfwidth \(L\), \(\|w''\|_{\mathrm{TV}}=4/L^2\); the three atoms have relative weights \(1,-2,1\). Let \(m\) be an even probability density of variance \(\sigma^2\) whose Fourier transform vanishes outside \([-2,2]\), and put \(m_a(x)=a m(ax)\), \(a=\Lambda/L\). As signed measures,
\[
 w(\cdot+z)-2w+w(\cdot-z)=(|z|-|\cdot|)_+*w'' .
\]
The evenness of \(m\) cancels the first-order shift. Young's inequality for the total variation and \(\|(|z|-|\cdot|)_+\|_1=z^2\) give
\[
 \|w*m_a-w\|_1\le\frac{\|w''\|_{\rm TV}}{2}\frac{\sigma^2}{a^2}
 =\frac{2\sigma^2}{\Lambda^2}.
\]
For the actual two-preparation signal \(f(t)=u_{B,d}(t)-u_{A,d}(t)\), \(|f|\le1/4\) on the entire real axis. Hence the error in its mean is at most \(\sigma^2/(2\Lambda^2)\), independent of dimension. The new weight still involves only gap frequencies \(|E_a-E_b|\le2\Lambda/L=16\Lambda/d^2\) for \(L=d^2/8\).

For \(m(x)=3\,\mathrm{sinc}^4(x/2)/(4\pi)\), with \(\mathrm{sinc}(x)=\sin(x)/x\), the variance is three by \(\int_0^\infty\sin^4(u)du/u^2=\pi/4\). The absolute mean error is thus at most \(3/(2\Lambda^2)\). The corresponding first-order bound is \(3\ln2/(\pi\Lambda)\) and can still be used for very small \(\Lambda\).

A slightly sharper optional kernel takes \(\phi(k)=\cos(\pi k/2)\mathbf1_{[-1,1]}(k)\) and \(m=|\mathcal F^{-1}\phi|^2\), with the unitary Fourier convention. Its density is \(\pi\cos^2(x)/(2[(\pi/2)^2-x^2]^2)\) with removable singularities. Its variance, \(\|\phi'\|_2^2=\pi^2/4\), is optimal by the Dirichlet Poincaré inequality among these normalized square-bandlimited kernels. The mean error is \(\pi^2/(8\Lambda^2)\). Positivity of the original compact window is preserved in either argument; smoothing itself has infinite time support. To keep a finite-volume quench certificate valid, first transfer the original compact window, then apply the spectral filter to the finite system's globally defined signal.