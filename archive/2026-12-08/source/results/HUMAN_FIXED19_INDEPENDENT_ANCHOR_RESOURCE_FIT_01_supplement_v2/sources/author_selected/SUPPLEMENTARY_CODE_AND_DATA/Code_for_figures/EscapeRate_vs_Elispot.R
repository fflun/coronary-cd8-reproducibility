escapeRate = c(0.38,
               0.26,    #                0.2685,
               0.5098,
               0.0689,
               0.2582,
               0.2861,
               0.2861,
               0.1082,
               0.4813,
               0.0532,
               0.0565,
               0.0625,
               0.1243,
               0.1025,
               0.0303
)


elispot = c(2425,
            55,
            1992.5,
            67.5,
            655,
            230,
            997.5,
            50,
            750,
            195,
            150,
            261,
            854,
            220,
            363
)


# MODIFIED WITH LTHPVTK
escapeRate_2 = c(0.387,  # HPV
                 0.387,   #LTHP
                 0.24,    # HSK               0.2685,
                 0.5098,
                 0.0689,
                 0.2582,
                 0.2861,
                 0.2861,
                 0.1082,
                 0.4813,
                 0.0532,
                 0.0565,
                 0.0625,
                 0.1243,
                 0.1025,
                 0.0303
)


elispot_2 = c(2425,
              1385,
              55,
              1992.5,
              67.5,
              655,
              230,
              997.5,
              50,
              750,
              195,
              150,
              261,
              854,
              220,
              363
)

lab = c("HPV","LTHPV","HSK","KLV","TLS","VRM","TSI","SIL","AWE","HYP","GPR","HPN","REAQ","KSK","RAQ","RLG")

a = summary(lm(escapeRate_2~log10(elispot_2)))

pdf("~/Documents/Jerome/Kirby/HCV/EscapeRate_vs_Elispot.pdf", height = 3.5, width = 3.8)
ggplot(DA2, aes(log10(elispot_2), escapeRate_2)) +
  geom_point() +
  theme_classic() + 
  geom_smooth(method='lm',color='red') + 
  theme(axis.title = element_text(face="bold")) +
  labs(y="Rate of escape (per day)",
       x=bquote(bold("IFN-"*gamma~"ELISpot (log" [10] *"(SFU / million PBMC))")),
       title = paste0("Coeff. (slope) = ", round(a$coefficients[2],3), " (p=", round(a$coefficients[8],3), ")")) +
  coord_cartesian(ylim=c(0,0.50))
dev.off()

