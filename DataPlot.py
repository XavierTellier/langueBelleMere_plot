from pathlib import Path
import csv
import re

import matplotlib.pyplot as plt


DATA_DIR = Path(__file__).resolve().parent
TEST_FILES = [DATA_DIR / f"Test{i}.csv" for i in range(6)]
SPECIMENS_FILE = DATA_DIR / "Specimens.csv"

#
#  7 juillet 2026 --------------------------------------------------------------
#
#      Ce code crée les courbes expérimentales des expés sur langue de belle mere menées au 
#           PMMH les 30 juin et 2 juillet 2026
#       Il les compare avec les pressions prédites par des modèles théoriques
#


"""Paramètres """
c = 2.5 # Param très arbitraire, c = EI/BW 



def nombre(texte):
    """Convertit un nombre avec une virgule decimale; renvoie None si vide."""
    texte = texte.strip()
    if not texte:
        return None
    return float(texte.replace(",", "."))


def lire_test(chemin):
    """Lit p_atm dans les commentaires, puis les colonnes experimentales."""
    lignes = chemin.read_text(encoding="utf-8-sig").splitlines()

    p_atm = None
    debut_tableau = None
    for i, ligne in enumerate(lignes):
        if ligne.lstrip().startswith("#") and "p_atm" in ligne:
            resultat = re.search(r"p_atm\s*:\s*([0-9]+(?:,[0-9]+)?)", ligne)
            if resultat:
                p_atm = nombre(resultat.group(1))
        if ligne.startswith("p_mesure_Pa"):
            debut_tableau = i
            break

    if p_atm is None or debut_tableau is None:
        raise ValueError(f"p_atm ou en-tete introuvable dans {chemin.name}")

    lecteur = csv.DictReader(lignes[debut_tableau:], delimiter=";")
    L, p_exp, diametre = [], [], []
    for ligne in lecteur:
        longueur = nombre(ligne.get("L_cm", ""))
        pression = nombre(ligne.get("p_mesure_Pa", ""))
        if longueur is None or pression is None:
            continue

        L.append(longueur)
        p_exp.append(pression - p_atm)
        diametre.append(nombre(ligne.get("D_dm", "")))

    return L, p_exp, diametre


def lire_specimens(chemin):
    """Renvoie les parametres de chaque specimen, indexes par S0, S1, etc."""
    with chemin.open(encoding="utf-8-sig", newline="") as fichier:
        lecteur = csv.DictReader(fichier, delimiter=";")
        specimens = {}
        for ligne in lecteur:
            specimens[ligne["Specimen"]] = {
                "Specimen": ligne["Specimen"],
                "Commentaire": ligne["Commentaire"],
                "E_GPa": nombre(ligne["E_GPa"]),
                "b_mm": nombre(ligne["b_mm"]),
                "t_mm": nombre(ligne["t_mm"]),
                "Rspirale_mm": nombre(ligne["Rspirale_mm"]),
                "Wtube_mm": nombre(ligne["Wtube_mm"]),
                "B_Nm": nombre(ligne["B_Nm"]),
            }
    return specimens


def p_mod1(parametres):
    """Calcule la pression modele - 
        déterminée à partir des énergies du ressort et pneumatique
    """
    E = 1e9 * parametres["E_GPa"]
    b = 0.001 * parametres["b_mm"]
    t = 0.001 * parametres["t_mm"]
    Rspir = 0.001 * parametres["Rspirale_mm"]
    Wtube = 0.001 * parametres["Wtube_mm"]
    B = parametres["B_Nm"]

    pi = 3.1416
    I = b*t**3/12
    Rtube = Wtube/pi

    return (
        0.001 * 1/(2*pi*Rtube**2)*( E*I/Rspir**2 ) # kPa
    )


def p_mod2_B(parametres):
    """Calcule la seconde pression modele avec B."""
    E = 1e9 * parametres["E_GPa"]
    b = 0.001 * parametres["b_mm"]
    t = 0.001 * parametres["t_mm"]
    Rspir = 0.001 * parametres["Rspirale_mm"]
    Wtube = 0.001 * parametres["Wtube_mm"]
    B = parametres["B_Nm"]
    pi = 3.1416
    I = b*t**3/12
    Rtube = Wtube/pi

    k0 = 1/Rspir
    EI1 = c*B*Wtube
    EIr = E*I
    k1 = k0 * EIr/(EIr+EI1)

    return (
        #0.001 * 1/(2*pi*Rtube**2)*( (E*I-c*B*Wtube)/Rspir**2 + 2*B*Wtube/(Rtube**2) )  # kPa
        0.001 * 1/(2*pi*Rtube**2)*( EIr*(2*k0*k1-k1**2) - EI1*k1**2 + 2*B*Wtube/(Rtube**2) )  # kPa
    )


def p_mod3_Jose(parametres):
    """Calcule le modele de Jose."""
    E = 1e9 * parametres["E_GPa"]
    b = 0.001 * parametres["b_mm"]
    t = 0.001 * parametres["t_mm"]
    Rspir = 0.001 * parametres["Rspirale_mm"]
    Wtube = 0.001 * parametres["Wtube_mm"]
    B = parametres["B_Nm"]

    pi = 3.1416
    I = b*t**3/12
    Rtube = Wtube/pi
    M0 = E*I/Rspir
    return (
        0.001 * M0 / (2*pi*Rtube**3) # kPa
    )



def ajouter_fleche_premier_segment(axe, x, y, couleur):
    """Ajoute une fleche du 1er vers le 2e point (sens des lignes du CSV)."""
    if len(x) < 2:
        return

    # La fleche couvre la partie centrale du segment pour rester bien visible.
    x_debut = x[0] + 0.25 * (x[1] - x[0])
    y_debut = y[0] + 0.25 * (y[1] - y[0])
    x_fin = x[0] + 0.75 * (x[1] - x[0])
    y_fin = y[0] + 0.75 * (y[1] - y[0])
    axe.annotate(
        "",
        xy=(x_fin, y_fin),
        xytext=(x_debut, y_debut),
        arrowprops={"arrowstyle": "->", "color": couleur, "lw": 2},
    )


def tracer_tests():
    figure, axes = plt.subplots(2, 3, figsize=(15, 8), constrained_layout=True)
    couleur_p = "tab:blue"
    couleur_d = "tab:orange"
    specimens = lire_specimens(SPECIMENS_FILE)

    for numero, (axe_p, fichier) in enumerate(zip(axes.flat, TEST_FILES)):
        L, p_exp, diametre = lire_test(fichier)

        courbe_p, = axe_p.plot(
            L, p_exp, "o-", color=couleur_p, label="p_exp (kPa)"
        )
        axe_p.set_xlabel("L (cm)")
        axe_p.set_ylabel("p_exp (kPa)", color=couleur_p)
        axe_p.set_ylim(bottom=0)
        axe_p.tick_params(axis="y", labelcolor=couleur_p)
        axe_p.grid(True, alpha=0.3)
        ajouter_fleche_premier_segment(axe_p, L, p_exp, couleur_p)

        parametres = specimens[f"S{numero}"]
        p_mod_sans_b = p_mod1(parametres)
        p_mod_avec_b = p_mod2_B(parametres)
        p_mod_jose = p_mod3_Jose(parametres)
        courbe_mod_sans_b = axe_p.axhline(
            p_mod_sans_b,
            color="red",
            linestyle="-",
            label="p_mod (B=0) (kPa)",
        )
        courbe_mod_avec_b = axe_p.axhline(
            p_mod_avec_b,
            color="red",
            linestyle="--",
            label="p_mod (avec B) (kPa)",
        )
        courbe_mod_jose = axe_p.axhline(
            p_mod_jose,
            color="green",
            linestyle=":",
            linewidth=2,
            label="p_mod3 Jose (kPa)",
        )

        # Inclut toujours les trois lignes modeles dans l'axe, avec 8 % de marge.
        pression_max = max(
            p_exp + [p_mod_sans_b, p_mod_avec_b, p_mod_jose]
        )
        axe_p.set_ylim(0, max(1.0, pression_max * 1.08))

        axe_d = axe_p.twinx()
        points_d = [(l, d) for l, d in zip(L, diametre) if d is not None]
        L_d = [point[0] for point in points_d]
        D_d = [point[1] for point in points_d]
        courbe_d, = axe_d.plot(
            L_d, D_d, "s-", color=couleur_d, label="diam_rouleau (dm)"
        )
        axe_d.set_ylabel("diam_rouleau (dm)", color=couleur_d)
        axe_d.set_ylim(bottom=0)
        axe_d.tick_params(axis="y", labelcolor=couleur_d)

        axe_p.set_title(
            f"Rspirale={parametres['Rspirale_mm']:g}mm, "
            f"t={parametres['t_mm']:g}mm, "
            f"poche {parametres['Wtube_mm']:g}mm"
        )
        axe_p.legend(
            [
                courbe_p,
                courbe_d,
                courbe_mod_sans_b,
                courbe_mod_avec_b,
                courbe_mod_jose,
            ],
            [
                courbe_p.get_label(),
                courbe_d.get_label(),
                courbe_mod_sans_b.get_label(),
                courbe_mod_avec_b.get_label(),
                courbe_mod_jose.get_label(),
            ],
            loc="best",
            fontsize="small",
        )

    figure.suptitle("Pression experimentale et diametre du rouleau")
    plt.show()


if __name__ == "__main__":
    tracer_tests()
