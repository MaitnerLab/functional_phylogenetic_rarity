# Species photographs

Third-party images of the example species in Figure 6c,d of the manuscript.

**These files are not covered by the repository's MIT licence.** Each image belongs to its author and is
reused here under the licence listed below. Reuse of any image must follow that licence and credit its author.

- Every image is in the public domain or under a Creative Commons Attribution (CC BY) or CC0 licence.
- No image carries a share-alike, non-commercial or no-derivatives condition. Share-alike images that were
  fetched in earlier versions were removed on 2026-11-06, because the figure is published in a CC BY article.
- Images are stored as downloaded. The figure script crops each to a square and resizes it; exceptions are
  noted in the table.

## How the files were obtained

1. `R/fetch_species_photos.R` takes the species list in `tables/species_shift_labelled.csv` and downloads the
   Wikipedia page image, or the first Wikimedia Commons search hit, whose licence is CC0, public domain or CC BY.
2. `R/apply_photo_overrides.R` replaces or drops individual images using the hand-picked choices in
   `tables/species_photo_overrides.csv` (most replacements come from iNaturalist).
3. `R/build_fig_species_shift.R composite` builds Figure 6 and writes the credits table used in the
   Supplementary Information, `tables/TableS18_figure6_photo_credits.csv`.

The machine-readable record of licences and sources is `tables/species_photo_credits.csv`. If the fetch script
is rerun, rerun the override script after it and update the table below.

## Files

| File | Species | In Figure 6 | Author | Licence | Source | Notes |
|---|---|---|---|---|---|---|
| Alticola_semicanus.jpg | *Alticola semicanus* | no | not recorded at source | CC BY 4.0 | https://commons.wikimedia.org/wiki/File:Alticola_semicanus.jpg | Species dropped from the figure examples. |
| Apteryx_owenii.jpg | *Apteryx owenii* | yes | John Gerrard Keulemans | Public domain | https://commons.wikimedia.org/wiki/File%3AApteryx%20owenii%200.jpg | Illustration. |
| Atlantisia_rogersi.jpg | *Atlantisia rogersi* | yes | HubertHauser~commonswiki (assumed; no author recorded at source) | Public domain | https://commons.wikimedia.org/wiki/File%3AAtlantisia%20rogersi%20scematic.jpg | Illustration. Padded to a square in the figure instead of cropped. |
| Caprimulgus_manillensis.jpg | *Caprimulgus manillensis* | no | Albert Abadicio | CC BY 4.0 | https://commons.wikimedia.org/wiki/File%3APhilippineNightjar-04072024-SOCMED.jpg | Shown until December 2026; no longer an example since the examples were limited to one species per genus. |
| Dromiciops_gliroides.jpg | *Dromiciops gliroides* | yes | Pablo Silva | CC BY 4.0 | https://commons.wikimedia.org/wiki/File%3ADromiciops_gliroides_I.jpg |  |
| Euplectes_progne.jpg | *Euplectes progne* | no | Mohanr53 at English Wikipedia | Public domain | https://commons.wikimedia.org/wiki/File%3AEuplectes%20progne%20male%20South%20Africa%20cropped.jpg | Shown until December 2026; no longer an example since the examples were limited to one species per genus. |
| Gallirex_porphyreolophus.jpg | *Gallirex porphyreolophus* | yes | scaup | CC BY 4.0 | https://www.inaturalist.org/photos/271142978 |  |
| Horornis_seebohmi.jpg | *Horornis seebohmi* | yes | Forest Botial-Jarvis | CC BY 4.0 | https://www.inaturalist.org/photos/344618684 | Cropped towards the bird. |
| Lavia_frons.jpg | *Lavia frons* | yes | Dries Sagaert | Public domain | https://commons.wikimedia.org/wiki/File%3AYellow-Winged_Bat.jpeg |  |
| Leptosomus_discolor.jpg | *Leptosomus discolor* | yes | Brian Ralphs from Berkhamsted, Hertfordshire, UK | CC BY 2.0 | https://commons.wikimedia.org/wiki/File%3AMale_cuckoo_roller.jpg |  |
| Margarobyas_lawrencii.jpg | *Margarobyas lawrencii* | yes | Jay Pruett | CC BY 4.0 | https://www.inaturalist.org/photos/303727318 | Cropped towards the bird. |
| Melomys_obiensis.jpg | *Melomys obiensis* | no | not recorded at source | CC0 | https://commons.wikimedia.org/wiki/File:Melomys_obiensis.jpg | Museum specimen, so not used; the species has a text label. |
| Molothrus_oryzivorus.jpg | *Molothrus oryzivorus* | no | avocat | CC BY 4.0 | https://www.inaturalist.org/photos/733807921 | Shown until December 2026; no longer an example since the examples were limited to one species per genus. |
| Opisthocomus_hoazin.jpg | *Opisthocomus hoazin* | yes | CH Hemphill | CC BY 4.0 | https://www.inaturalist.org/photos/11263278 |  |
| Ornithorhynchus_anatinus.jpg | *Ornithorhynchus anatinus* | yes | garywwilson | CC BY 4.0 | https://www.inaturalist.org/photos/108576838 |  |
| Orycteropus_afer.jpg | *Orycteropus afer* | yes | Kelly Abram | CC BY 4.0 | https://commons.wikimedia.org/wiki/File%3AOrycteropus_afer_175359469.jpg |  |
| Platyspiza_crassirostris.jpg | *Platyspiza crassirostris* | yes | egorbirder | CC BY 4.0 | https://www.inaturalist.org/photos/331684493 |  |
| Solenodon_paradoxus.jpg | *Solenodon paradoxus* | yes | Solenodon joe | CC BY 3.0 | https://commons.wikimedia.org/wiki/File:Hispaniolan_Solenodon.jpg | Cropped to the animal, which leaves out a logo and web address overlaid on the original. |
| Struthio_camelus.jpg | *Struthio camelus* | yes | Andrew Allen | CC BY 4.0 | https://www.inaturalist.org/photos/55506762 |  |
| Struthio_molybdophanes.jpg | *Struthio molybdophanes* | no | Christiaan Kooyman | Public domain | https://commons.wikimedia.org/wiki/File%3ASomali_ostrich.jpg | Shown until December 2026; no longer an example since the examples were limited to one species per genus. |
| Talpa_altaica.jpg | *Talpa altaica* | yes | Tarbosaurus 78 | CC BY 4.0 | https://commons.wikimedia.org/wiki/File%3A%D0%A1%D0%B8%D0%B1%D0%B8%D1%80%D1%81%D0%BA%D0%B8%D0%B9%20%D0%BA%D1%80%D0%BE%D1%82.jpg |  |
| Tarsipes_rostratus.jpg | *Tarsipes rostratus* | yes | Simon Colenutt | CC BY 4.0 | https://commons.wikimedia.org/wiki/File%3ATarsipes_rostratus_325231884.jpg |  |
| Thaumastura_cora.jpg | *Thaumastura cora* | yes | David F. Belmonte | CC BY 4.0 | https://www.inaturalist.org/photos/354570871 |  |
| Vanellus_duvaucelii.jpg | *Vanellus duvaucelii* | yes | Jean-Paul Boerekamps | CC0 1.0 | https://www.inaturalist.org/photos/112510291 |  |

Licences were read from the source pages on the dates the files were fetched (October to December 2026).
Two source pages record no author: the Inaccessible Island rail drawing and the two unused images.
