import numpy as np
import matplotlib.pyplot as plt

from scipy.stats import expon

def plot_distribution(ax,pdf_,r_,lp_,color):

    x = np.linspace(0, 5, 1000)  # Range of x values

    ax.plot(x, pdf_(x), label='PDF, $\lambda$ = {}'.format(lp_), color=color)
    ax.plot(lp_, pdf_(lp_),'+'+color, markersize=12)
    #ax.plot([0,lp_], [pdf_(lp_),pdf_(lp_)],'--'+color)
    #ax.plot([lp_,lp_], [0,pdf_(lp_)],'--'+color)

    avg_ = np.mean(r_)

    ax.plot(avg_, pdf_(avg_),'x'+color, markersize=12)
    ax.hist(r_, bins=30, density=True, alpha=0.5, label='Random Samples $\lambda$ = {}'.format(lp_), color=color)
    ax.text(lp_, pdf_(lp_),'$\lambda$ = {}'.format(lp_),fontsize=16 )

def get_pdf(avg):
    return lambda x : np.exp(-1./avg * x)/avg

if __name__ == "__main__":

    sample_size = 100000
    
    avg0 = .5
    pdf0 = get_pdf(avg0)
    r0 = expon.rvs(scale=avg0, size=sample_size)
    print(np.mean(r0))

    avg1 = 2.0
    pdf1 = get_pdf(avg1)
    r1 = expon.rvs(scale=avg1, size=sample_size)
    print(np.mean(r1))

    
    fig, ax = plt.subplots(figsize=(10, 6))

    plot_distribution(ax,pdf0,r0,avg0,'C0')
    plot_distribution(ax,pdf1,r1,avg1,'C1')

    
    ax.set_xlabel('x')
    ax.set_ylabel('Density / Probability')
    ax.legend()
    ax.grid()
    ax.set_xlim(0, 6)

    plt.show()