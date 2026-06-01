# Τρισδιάστατη Εξίσωση Διάχυσης Θερμότητας

Αναλυτική λύση και διαδραστική οπτικοποίηση της 3D εξίσωσης διάχυσης θερμότητας με μέθοδο χωρισμού μεταβλητών (Fourier-Sine).

---

## Πρόβλημα

$$\frac{\partial u}{\partial t} = \alpha\left(\frac{\partial^2 u}{\partial x^2} + \frac{\partial^2 u}{\partial y^2} + \frac{\partial^2 u}{\partial z^2}\right), \quad (x,y,z)\in(0,1)^3,\quad t>0$$

**Αρχική συνθήκη:**

$$u(x,y,z,0) = 100\exp\!\left[-50\left((x-0.5)^2+(y-0.5)^2+(z-0.5)^2\right)\right]$$

**Οριακές συνθήκες Dirichlet:** $u = 0$ και στις έξι πλευρές του κύβου.

---

## Αναλυτική Λύση

Με χωρισμό μεταβλητών $u = X(x)Y(y)Z(z)T(t)$ και επίλυση των προβλημάτων Sturm-Liouville ανά διεύθυνση, η λύση είναι:

$$u(x,y,z,t) = \sum_{n=1}^{\infty}\sum_{m=1}^{\infty}\sum_{p=1}^{\infty} B_{nmp}\sin(n\pi x)\sin(m\pi y)\sin(p\pi z)\,e^{-\alpha\pi^2(n^2+m^2+p^2)t}$$

με συντελεστές:

$$B_{nmp} = 8\,I_n\,I_m\,I_p, \qquad I_n = 100^{1/3}\sqrt{\frac{\pi}{50}}\,e^{-\frac{n^2\pi^2}{200}}\sin\!\left(\frac{n\pi}{2}\right)$$

Μόνο οι **περιττοί** όροι $n,m,p = 1,3,5,\ldots$ συνεισφέρουν λόγω συμμετρίας.

---

## Δομή αρχείων

```
├── main.tex          # Αναφορά LaTeX (θεωρία + λύση)
├── bib.bib           # Βιβλιογραφία
├── visualization.py     # Διαδραστική οπτικοποίηση Python
└── images/
    └── logo.png      # Λογότυπο ΑΠΘ (για compile του LaTeX)
```

---

## Οπτικοποίηση

Το `heat3d_viz.py` δημιουργεί διαδραστικό παράθυρο με **slider χρόνου** και τέσσερα panels:

| Panel | Περιεχόμενο |
|-------|-------------|
| Heatmap τομής $z=0.5$ | Ισόθερμες καμπύλες για τρέχον $t$ |
| $u_{max}$ vs $t$ | Εκθετική φθίνουσα καμπύλη με δείκτη $\tau$ |
| Fourier συντελεστές | $\|B_{nnn}\|$ για διαγώνιους όρους |
| 3D scatter | Κατανομή θερμοκρασίας στον κύβο |

---

## Εγκατάσταση και εκτέλεση

```bash
pip install numpy matplotlib
python heat3d_viz.py
```

Για το LaTeX (χρειάζεται το `logo.png` στον φάκελο `images/`):

```bash
pdflatex main.tex
bibtex main
pdflatex main.tex
pdflatex main.tex
```

---

## Παράμετροι

Στο `visualization.py` μπορείς να αλλάξεις:

| Μεταβλητή | Προεπιλογή | Περιγραφή |
|-----------|-----------|-----------|
| `alpha` | `1.0` | Θερμική διαχυτότητα |
| `N_max` | `7` | Μέγιστος αριθμός Fourier όρων |
| `GRID` | `32` | Ανάλυση πλέγματος |

---

## Βιβλιογραφία

- Τσίτας Ν., Μάργαρης Α. — *Εφαρμοσμένα Μαθηματικά*, Κλειδάριθμος 2024
- Carslaw H.S., Jaeger J.C. — *Conduction of Heat in Solids*, Oxford 1959
- Haberman R. — *Applied PDE with Fourier Series and BVPs*, Pearson 2012
- Strauss W.A. — *Partial Differential Equations: An Introduction*, Wiley 2008
- Evans L.C. — *Partial Differential Equations*, AMS 2010

---

**Σπυριδόπουλος Γεώργιος** · ΑΕΜ 4619 · gspyridop@csd.auth.gr  
Τμήμα Πληροφορικής · ΑΠΘ