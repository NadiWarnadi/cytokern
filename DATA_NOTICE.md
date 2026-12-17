# Pemberitahuan Data Pihak Ketiga

Kode sumber Cytokern berlisensi **Apache-2.0**, namun data ilmiah yang ditarik melalui skrip `etl/` tunduk pada syarat lisensi masing-masing penyedia:

- **Sumber terbuka untuk integrasi lokal & atribusi (periksa ketentuan terbaru masing-masing sebelum redistribusi):** PubChem, ChEBI, NCBI Taxonomy, UniProt, Reactome, BioModels, BiGG Models, BioNumbers.
- **Sumber berlisensi ketat (seperti KEGG):** Repositori ini tidak menyimpan dan tidak menerima *pull request* yang berisi salinan massal/dump data berlisensi terbatas.
- **Praktik standar repo:** Yang disimpan di Git adalah `data/schema.sql`, skrip pengambil data `etl/`, serta file `data/seed/` berukuran kecil yang telah terverifikasi asal-usul dan lisensinya.
