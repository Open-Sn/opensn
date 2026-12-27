Postprocessing
==============

Postprocessing tutorials turn transport solutions into scalar quantities suitable for analysis,
comparison, and reporting. The examples cover regional reaction rates, cross-section sensitivity,
boundary leakage, partial and net currents through parts of a boundary, exporting transport
solutions for use by external programs, and assembling snapshot matrices from surface angular
fluxes in memory.

See the :doc:`postprocessor reference </userguide/post_processors>` for other supported reductions
and response multipliers.

.. toctree::
   :maxdepth: 1

   volume_postprocessors
   field_function_line
   cross_section_sensitivity
   absorption_reaction_rate
   boundary_leakage
   surface_postprocessors
   fuel_fission_rate
   cf252_flux_export
   surface_flux_snapshots
