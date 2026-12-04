# Envoie le dossier sebal_github vers le dépôt GitHub sebal-marahoue.
# Avant : créer le dépôt VIDE et public sur https://github.com/new (nom : sebal-marahoue).
# Lancer : clic droit → « Exécuter avec PowerShell », ou dans PowerShell :
#   powershell -ExecutionPolicy Bypass -File publier.ps1

$ErrorActionPreference = "Stop"
Set-Location -Path $PSScriptRoot
$depot = "https://github.com/vamihermann17-pixel/sebal-marahoue.git"

# Auteur des commits (demandé une seule fois)
if (-not (git config --global user.name)) {
    $nom = Read-Host "Votre nom (auteur des commits)"
    git config --global user.name "$nom"
}
if (-not (git config --global user.email)) {
    $mail = Read-Host "Votre adresse e-mail GitHub"
    git config --global user.email "$mail"
}

if (-not (Test-Path ".git")) { git init -b main }
git add .
git diff --cached --quiet
if ($LASTEXITCODE -ne 0) {
    git commit -m "ET SEBAL Marahoué : calcul Landsat, page web et mise à jour mensuelle"
}
if (-not (git remote)) { git remote add origin $depot }
git push -u origin main

Write-Host ""
Write-Host "Envoi terminé. Étapes suivantes sur GitHub (dépôt sebal-marahoue) :"
Write-Host " 1. Settings > Pages > Source : GitHub Actions"
Write-Host " 2. Actions > Mise à jour de l ET SEBAL > Run workflow"
Write-Host "Page : https://vamihermann17-pixel.github.io/sebal-marahoue/"
