# Metodo dei momenti in MAMMA

La prova standard usa entrambi i file di EXAMPLES/Method_Of_Moments senza modifiche. Il sistema AbAnDi comprende tre componenti, due fasi cristalline e due popolazioni per fase. Per ripetere tutte le prove dopo la compilazione e l'installazione, eseguire da questa cartella

```sh
python3 prove.py
python3 controlli.py
```

Entrambi i comandi accettano anche i nomi delle singole prove. La variabile di ambiente MAMMA consente di specificare un altro eseguibile.

## Correzioni

- Le densità dei cristalli sono calcolate alla pressione e temperatura della stessa iterazione. La frazione volumetrica di ogni fase si ricava dalla somma dei primi momenti di massa delle due popolazioni divisa per la densità del cristallo e per la frazione volumetrica della fase che lo trasporta. Entrambi i riepiloghi usano le frazioni così calcolate.
- La frazione iniziale dei microliti, fino a 10⁻⁵ per fase, è inclusa nella frazione prescritta. Il resto è assegnato ai fenocristalli.
- La legge di crescita attuale è indipendente dalla massa. Il termine di crescita del momento di ordine j è quindi proporzionale a j G Mⱼ₋₁. La valutazione diretta evita la quadratura che accedeva a una terza popolazione inesistente. Una legge dipendente dalla massa richiederebbe una nuova valutazione dell'integrale.
- La cinetica conserva le perturbazioni complesse usate per lo Jacobiano di Newton nei tratti regolari. Si assume che nucleazione e crescita siano nulle alla temperatura di liquidus e al di sopra di essa. Il modello non introduce un termine di dissoluzione.
- Nel calcolo della viscosità, la frazione di gas disciolto da sottrarre è la somma sulle specie. Il precedente prodotto fra vettori di dimensioni diverse rendeva inattendibile la viscosità e quindi la velocità ricavata dallo shooting.

## Verifiche

Il controllo legge il profilo completo e confronta i riepiloghi con lo stato allo sbocco. Verifica le frazioni ricostruite dai primi momenti, la conservazione di Ab+An e Di tra solido e fuso, i flussi numerici dei fenocristalli, la non negatività e le disuguaglianze fra momenti consecutivi. I bilanci sono specifici del sistema e dell'assenza di sorgenti laterali in questo esempio.

| Prova | Passo massimo (m) | Velocità iniziale stimata (m/s) | Velocità trovata (m/s) | Pressione di uscita (Pa) | Mach | Frazione cristallina | Errore massimo relativo di portata |
|---|---:|---:|---:|---:|---:|---:|---:|
| standard | 5 | 1,9 | 9,906522 | 2 296 830,95 | 1,000136 | 0,441753 | 6,8 × 10⁻¹¹ |
| fine_2m5 | 2,5 | 1,9 | 9,906522 | 2 296 929,77 | 1,000093 | 0,441739 | 5,2 × 10⁻¹¹ |
| stima_2p1 | 5 | 2,1 | 9,906491 | 2 297 050,36 | 1,000052 | 0,441752 | 7,8 × 10⁻¹¹ |
| due_momenti | 5 | 1,9 | 9,906522 | 2 296 830,94 | 1,000136 | 0,441753 | 4,5 × 10⁻¹¹ |

La prova due_momenti è stata effettuata con gfortran e le opzioni `-O2 -g -fcheck=bounds -ffpe-trap=zero,invalid,overflow`. Le altre prove usano il binario installato. Lo sbocco è sonico e la pressione supera quella atmosferica. Dimezzando il passo, la profondità di frammentazione passa da 1180,66 a 1180,12 m. Il confronto tra due passi misura la sensibilità alla discretizzazione e non determina l'ordine di convergenza.

I profili e i tre riepiloghi di Cylindrical, NC1, NC2, MSH, SHV, SHV_locale e PARICUTIN ST_9, ST_10 e ST_11 in ../shooting_shv/finale_mom coincidono byte per byte con quelli in ../shooting_shv/base.
