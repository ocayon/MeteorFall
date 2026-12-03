# MeteorFall

A numerical model of a meteoroid's flight through the atmosphere. It predicts the strewn field of meteorite fragments on the ground and reconstructs the heliocentric orbit of the meteoroid before it met the Earth. The model integrates the single-body drag and ablation equations in the Earth-fixed frame, with NRLMSISE-00 density, GFS winds and a hybrid discrete fragmentation model. It converts the observed entry state into Keplerian elements.

This repository ports and extends the MATLAB model from the bachelor thesis *Numerical model of the trajectory of meteoroids* (O. Cayon, ESEIAAT-UPC, 2020). The thesis validated the model on the Hamburg (Michigan) meteorite fall of 17 January 2018.

## Status

- [x] Model summary and code review ([docs](docs/README.md))
- [ ] Python port reproducing the thesis results (legacy mode)
- [ ] Bug fixes from the review, one at a time, with their effect on the results
- [ ] Orbit determination by backward N-body integration with uncertainties
- [ ] Source-region mapping (NEO group, Tisserand parameter, resonances, source-region probabilities)

## Documentation

**Model**
- [Model Summary](docs/model.md)
- [Orbit and Source Region](docs/source_region.md)

**Review**
- [Review of the Thesis Model and MATLAB Code](docs/review.md)

## License

MIT, see [LICENSE](LICENSE).
