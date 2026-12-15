#!/bin/bash
# Rebuild the test folder /tmp/app from the persistent folders
mkdir -p /tmp/app && cd /tmp/app
for f in tf_elliptic tf_eps tf_fibers tf_kratio tf_logK tf_lp_modes tf_lp_profile tf_metrics tf_overlaps tf_reference tf_emission tf_tissue_mc; do cp /mnt/user-data/uploads/$f.m . ; done
cp /mnt/user-data/uploads/tf_propagate_1.m tf_propagate.m
cd /mnt/user-data/outputs && cp pencil_beam_mc.m angular_convolution.m disk_convolution.m bsf_model.m anisotropic_mc.m pini_analysis.m hb_mu_a.m tissue_presets.m preset_model_params.m hemoglobin_extinction_prahl.csv tfv_operator.m tfv_propagate.m tfv_emission.m tf_emission_method.m tfv_exact_beta.m /tmp/app/
cp /mnt/user-data/outputs/OpticsApp/*.m /tmp/app/
cp /mnt/user-data/outputs/tr.m /tmp/app/ 2>/dev/null
ls /tmp/app | wc -l
