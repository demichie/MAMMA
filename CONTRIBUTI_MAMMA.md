# MAMMA · Contributi rispetto alla versione pubblica

**Álvaro Aravena Ponce è l’autore delle modifiche al codice già presenti nella cartella MAMMA da lui fornita rispetto al repository pubblico.** Il commit `a3c6b92` conserva i sette sorgenti del solutore nella versione consegnata da Álvaro. Il commit successivo contiene gli interventi numerici del 31 dicembre 2026, i test e la documentazione. La data di importazione non indica quando Álvaro ha sviluppato le estensioni.

Il confronto distingue tre versioni.

| Versione | Riferimento |
|---|---|
| Repository pubblico | [demichie/MAMMA, revisione 1324334](https://github.com/demichie/MAMMA/tree/13243347176188db2569ce8bbf29ffb752b52ddb), verificata su GitHub come HEAD di master al momento del confronto |
| Consegna di Álvaro | Sette sorgenti estratti da `MAMMA.zip` e verificati byte per byte nel commit `a3c6b92` |
| Codice consolidato | Versione del solutore nel commit successivo ad `a3c6b92`, compilata e verificata in una cartella isolata |

L’attribuzione segue la provenienza indicata da chi ha ricevuto la cartella. Per distinguere gli interventi ho confrontato i file dell’archivio prima con la versione pubblica, poi con il codice consolidato. L’archivio ha impronta SHA-256 `8cf594b07f3ba166f0ebcdd1c3bf754dcacb08ae7efa7ee2f83598898e7202ba`.

## 1. Sviluppi di Álvaro Aravena Ponce

### Modello fisico e geometria

1. **Trasporto dei litici.** Álvaro ha aggiunto una variabile e un’equazione per la frazione di litici nella fase magmatica. Ha introdotto i parametri del materiale, la temperatura e l’intervallo di ingresso lungo il condotto tramite `LITHICS_PARAMETERS`. L’apporto laterale entra nei bilanci di massa della miscela, dei litici e dell’energia. Con apporto attivo il bilancio deve includere la sorgente.
2. **Termodinamica e reologia.** Ha incluso i litici nella densità, nell’energia interna, nell’entropia, nell’energia libera di Gibbs e nella comprimibilità della fase. Ha aggiornato le frazioni di massa, i flussi di gas disciolto e di cristalli, i termini di rilassamento e le leggi di viscosità che dipendono dal contenuto solido. Ha adeguato gli indici delle variabili anche per il metodo dei momenti.
3. **Attrito alla parete.** Ha introdotto `get_fD_with_transition` e `calculate_viscous_forces_terms`. Il fattore di Darcy–Weisbach dipende dal numero di Reynolds, dalla rugosità relativa e dal diametro idraulico. Il codice raccorda il regime laminare e quello turbolento fra Re 2000 e 3000, valuta le forze per le due fasi e le pesa in funzione della frammentazione. Ha aggiornato anche il calcolo del numero capillare per la viscosità relativa delle bolle.
4. **Geometria esterna.** Il repository leggeva già il raggio da `DataRadius.txt`. Álvaro ha aggiunto la lettura di `DataEccentricity.txt` alle interfacce della griglia, consentendo di variare anche l’eccentricità lungo il condotto.
5. **Cristallizzazione di equilibrio.** Rispetto al repository, la routine `f_beta_eq` contiene nove nuovi rami di calcolo. I nomi nel sorgente sono `Mas-22`, `Kolumbo_Andesite`, `LasNieblas`, `Espejos`, `RDSP`, `RDCN`, `Tiramisu_2026`, `Quizapu_1946` e `Lascar_PomezBlanca`. Per i tre casi PARICUTIN consolidati la calibrazione utilizzata è `Mas-22`.
6. **Frammentazione per tasso di deformazione.** Ha predisposto l’opzione 3, i parametri `G_INF` e `FRAG_SR_THR` e il calcolo di viscosità e contenuto cristallino. Il calcolo della soglia è ancora commentato. Le prove PARICUTIN usano l’opzione 1 basata sulla frazione volumetrica di gas.

**Precisazione sulle calibrazioni.** Nella consegna e nel commit consolidato il controllo degli input accetta `Paricutin`, `Quizapu_1932` e `Quizapu_1846`, senza rami omonimi in `f_beta_eq`. Viceversa il ramo `Quizapu_1946` non figura fra i nomi accettati. L’elenco documenta il codice esistente senza dedurre equivalenze fra le calibrazioni.

### Altri materiali della consegna

Questi elementi erano già presenti nella cartella di Álvaro e sono rimasti locali, fuori da entrambi i commit.

- **Esempio SHV.** La variante di `EXAMPLES/SHV_Degruyter_2012/conduit_solver.inp` usa `Giordano_et_al2008`, `Costa2007` e una composizione in ossidi. L’esempio pubblico usa `Hess_and_Dingwell1996` senza correzione per le bolle.
- **Automazione e grafici.** `ChangingInput.f90` gestisce variazioni degli input ed esecuzioni. `PLOTTING_SCRIPTS/plot_solution.m` tiene conto della nuova colonna dei litici. La consegna comprende anche `load_data.m`, due copie di `plot_simulation.py` e un archivio degli script.
- **Altri file.** Le differenze di `src/c_main.f90` e `src/melts_fit.f90` sono di formattazione. `src/complexify.f90` è invariato. La consegna comprende anche copie alternative di `constitutive.f90`, archivi, input e risultati in `bin/`, eseguibili e file di compilazione. Le differenze di `configure`, `aclocal.m4`, `install-sh`, `missing` e dei due `Makefile.in` erano già presenti nell’archivio. I prodotti rigenerati durante la compilazione non sono conteggiati come sviluppi del modello.

## 2. Interventi del 31 dicembre 2026 sulla versione di Álvaro

1. **Newton e conservazione della massa.** Adattamento del solutore di IMEX-SfloW2D-dev (`8d7629f0`) con scalatura delle equazioni, controllo separato dei residui, tolleranza più stretta sul bilancio di massa, smorzamento della correzione e rifiuto delle iterazioni non valide. Il nuovo metodo è sempre attivo. Nella legge di Forchheimer sono state preservate le derivate della velocità relativa e del raccordo fra regimi nello Jacobiano. Questa correzione riguarda lo scambio fra fasi, distinto dall’attrito alla parete introdotto da Álvaro.
2. **Transizione geometrica.** Aggiunta delle interpolazioni monotone di Hermite `external_c1` cubica e `external_c2` quintica per raggio ed eccentricità. La derivata del raggio quadrato è calcolata dalla stessa interpolazione. Rimane disponibile l’interpolazione lineare `external`.
3. **Integrazione spaziale.** Revisione del controllo adattivo già esistente tramite confronto fra un passo intero e due mezzi passi, suddivisioni riferite a intervalli comuni fra le prove di shooting, limite facoltativo `DZ_LIMIT` e localizzazione della soglia di frammentazione per frazione gassosa.
4. **Shooting.** Ricerca automatica di un intervallo di velocità iniziali anche per SHV, distinzione fra arresto numerico e limite fisico, verifica dell’arrivo all’uscita e della condizione di pressione o di Mach. La soluzione salvata viene ricontrollata rispetto alla prova accettata. È disponibile `MACH_TOL`. Gli input storici privi del gruppo dei litici vengono letti con apporto nullo.
5. **Output.** Correzione degli indici e della ponderazione per le diverse specie gassose nel calcolo di densità, velocità di miscela e portata. Correzione delle frazioni di gas e cristalli nei riepiloghi e confronto automatico fra profilo, `MAMMA.out`, `*_exit.std` e `dakota.out`.
6. **Metodo dei momenti.** Il metodo era già nel repository pubblico. Sono stati corretti l’aggiornamento delle densità, la ricostruzione delle frazioni dai primi momenti, l’inventario iniziale dei microliti, la propagazione delle derivate complesse e gli accessi agli array. Per la legge attuale indipendente dalla massa si valuta direttamente il termine di crescita. Si è assunto che crescita e nucleazione siano nulle alla temperatura di liquidus e al di sopra di essa. I [controlli dedicati](EXAMPLES/verifica_originali/momenti/README.md) documentano questa scelta.
7. **Verifiche e documentazione.** Aggiunti il [programma di regressione](EXAMPLES/verifica_originali/regressione.py), i controlli dei profili e le istruzioni nel [README](README). La compilazione isolata ha riprodotto il binario installato. I nove casi provati sono SHV, MSH, Cylindrical, NC1, NC2, Method_Of_Moments e PARICUTIN ST_9, ST_10, ST_11. Il massimo errore relativo di portata fra questi casi senza apporto laterale è circa 5,2 × 10⁻¹⁰.

### Provenienza delle simulazioni PARICUTIN

**I casi di partenza, le simulazioni originali e i dati inviati separatamente sono di Álvaro Aravena Ponce.** Il lavoro del 31 dicembre comprende la ricostruzione degli input dai backup, il confronto dei profili, le nuove simulazioni della serie di 21 casi, i controlli di portata e le analisi di sensibilità. Per ST_10 sono disponibili entrambi i file geometrici di Álvaro. Per gli altri casi si è assunta la stessa eccentricità e si sono ricostruiti i raggi nodali dal raggio finale e dalla legge di restringimento. Il commit include gli input di regressione ST_9, ST_10 e ST_11 con interpolazione C2. I risultati estesi, i grafici, i PDF e gli archivi originali rimangono nella cartella di lavoro.

## 3. Mappa dei sette sorgenti consolidati

| File in src | Contributo di Álvaro Aravena Ponce | Interventi del 31 dicembre |
|---|---|---|
| [constitutive.f90](src/constitutive.f90) | Litici, reologia, attrito, calibrazioni e parametri di frammentazione | Derivate di Forchheimer, viscosità e cinetica dei momenti |
| [equations.f90](src/equations.f90) | Bilanci e sorgenti dei litici, forze di parete | Densità e frazioni cristalline dai momenti |
| [geometry.f90](src/geometry.f90) | Lettura dell’eccentricità esterna | Interpolazioni C1 e C2 |
| [init.f90](src/init.f90) | Inizializzazione e indici dei litici | Ripartizione iniziale fra microliti e fenocristalli |
| [inpout.f90](src/inpout.f90) | Parametri fisici, nuovi modelli, lettura e salvataggio dei litici | Compatibilità degli input, controlli, opzioni numeriche e riepiloghi |
| [parameters.f90](src/parameters.f90) | Indici dei litici | Limite di passo e tolleranza sonica |
| [steady_solver.f90](src/steady_solver.f90) | Adeguamento ai litici e predisposizione del criterio per tasso di deformazione | Newton, controllo del passo, frammentazione volumetrica e shooting |
