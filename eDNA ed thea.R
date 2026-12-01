#eDNA lab experiment 
#Aedes albopictus
#December 2026 
#Thea Schwingshackl 
#first draft by Mourine Yegon





#0) setup -------------
##0.1)load packages ------------
library(readxl)
library(ggplot2)
library(dplyr)
library(outliers)
library(tidyr)
library(patchwork)#combine ggplots
library(tidyverse)
library(FactoMineR)
library(factoextra)

## 0.2) set working directory ----------------
setwd("C:/Users/Thea/ucloud/eDNA experiment/R eDNA")
getwd()


#1) copy numbers --------------------
#get the copy numbers per ct value --> from the dilution series 

##1.1) get data------------------
dilution <- read_excel("eDNA data/City Invaders Lab Detection Dataset.xlsx", 
                       sheet = "Dilution series")
names(dilution)
str(dilution)


##1.2) clean and calculate ------------------
#only keep copy numbers greater than 0 
dilution <- dilution[dilution$Copy_no != 0, ]
#and where Ct value is not 0 
dilution <- dilution[dilution$Ct != 0, ]

standard_curve <- lm(
  Ct ~ log10(Copy_no),
  data = dilution
)
summary(standard_curve)

## 1.3) plot to check ----------------
ggplot(dilution,
       aes(x = log10(Copy_no), y = Ct)) +
  geom_point(size = 3, colour = "#2563EB") +
  geom_smooth(method = "lm", se = TRUE,
              colour = "#172554") +
  theme_classic() +
  labs(
    x = "Log10 target copy number",
    y = "Ct value"
  )

#get values for later corrections 
slope <- coef(standard_curve)[2]
intercept <- coef(standard_curve)[1]

#2) density ------------------
##2.1) import data------------------
data_raw <- read_excel("eDNA data/City Invaders Lab Detection Dataset.xlsx", sheet = "eDNA screening_Density Exp")
data_raw

##2.2)  cleanup ------
##Replace those with 0 values (no ct) with NA- To not skew the plot

data <- data_raw %>%mutate(Detection = ifelse(Ct == 0, "0", "1"),Ct = na_if(Ct, 0))

data<- data[data$Treatment != "D2",]#this is a labelling mistake, remove 

#further, there were a few "blanks" which were not acually blanks 
#just tests if everything works in the lab
#remove those 
#CLE 082, CLE 086

data <- data[data$Sample != c("CLE 082", "CLE 086"),] #after removing these it looks much better 


## 2.3) plot data ----------------
## LETS try remove outliers from each sample using outliers package

outlier <- data %>%
  group_by(Treatment, Sample) %>%
  mutate(
    Q1 = quantile(Ct, 0.25, na.rm = TRUE),
    Q3 = quantile(Ct, 0.75, na.rm = TRUE),
    IQR_value = IQR(Ct, na.rm = TRUE),
    Lower_limit = Q1 - 1.5 * IQR_value,
    Upper_limit = Q3 + 1.5 * IQR_value,
    Potential_outlier = if_else(
      is.na(Ct),
      NA,
      Ct < Lower_limit | Ct > Upper_limit)) %>%
  ungroup()

outlier %>%
  filter(Potential_outlier == TRUE)

data_final <- outlier %>%
  filter(Potential_outlier == FALSE)

## AND calulate the means of the samples before plotting

means <- data_final %>%
  group_by(Treatment, Sample) %>%
  summarise( Mean_Ct = if (all(is.na(Ct))) NA_real_ else mean(Ct, na.rm = TRUE), Detections = sum(!is.na(Ct)),
    .groups = "drop" )

means$Treatment <- factor(
  means$Treatment,
  levels = c("D", "D1", "D3", "D5", "D10", "D20"))

##2.4) plot-------------------

data$Treatment <- factor(data$Treatment,
                                   levels = c("D", "D1", "D3",
                                              "D5", "D10", "D20"))
### 2.4.1) density --------------
p1_density<- ggplot(means,aes(x = Treatment, y = Mean_Ct)) +
   geom_boxplot(outlier.shape = NA, size = 0.8) +
  geom_hline(yintercept = 35.95, #this is the calculated LOD, based on dilution series with know copy nr
  linetype = "dashed", colour = "black",linewidth = 0.7) +
  annotate( "text", x = Inf,y = 35.95,label = "LOD", hjust = 1.2,vjust = -0.5,size = 3.5) +
  
  geom_jitter(
    aes(colour = factor(Detections)),size = 2.5,alpha = 0.8,width = 0.08) +#plot each single dot
  
  stat_summary(fun = mean,geom = "crossbar",width = 0.5,colour = "red",linewidth = 0.5) +
  
  scale_colour_manual( values = c("1" = "#38BDF8", "2" = "#2563EB","3" = "#172554"),
    name = "Detections")+
  labs( x = "Density",y = "Mean Ct-value",title = "Density Experiment") +
  theme_bw() 
p1_density


### 2.4.2) Percent detections----------------
sample <- data %>% filter(!is.na(Species)) %>%
  group_by(Treatment, Sample) %>%
  summarise(
    Sample_detection = if_else(
      any(Detection == 1, na.rm = TRUE),
      "Detection",
      "Non-detection"
    ),
    .groups = "drop"
  )

treatment <- sample %>% filter(!is.na(Sample_detection)) %>%
  group_by(Treatment, Sample_detection) %>%
  summarise(
    N = n(),
    .groups = "drop"
  ) %>%
  group_by(Treatment) %>%
  mutate(
    Percentage = N / sum(N) * 100
  )

p2_density<- ggplot(treatment,aes(x = Treatment, y = Percentage, fill = Sample_detection)) +
  geom_bar(stat = "identity", width = 0.53, position= position_stack(reverse=T)) +
   scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20), expand = c(0, 0)) +
  scale_fill_manual(values = c("Detection" = "#5B189A","Non-detection" = "#E6D5F0")) +
  
  labs( x = "Density",y = "Samples (%)",fill = "Sample Detection status",
  title = "Detection frequency across treatments") +
  
  theme_bw() 
p2_density


###2.4.3) percent of values below LOD-------------
Sample_LOD <- data %>%group_by(Treatment, Sample) %>%
  summarise( Sample_LOD = case_when(
      all(is.na(Below_LOD)) ~ NA_character_,
      all(Below_LOD[!is.na(Below_LOD)] == 1) ~ "Below LOD",
      TRUE ~ "Above LOD" ),.groups = "drop")

LOD_detection <- Sample_LOD %>%filter(!is.na(Sample_LOD)) %>%
  group_by(Treatment, Sample_LOD) %>%
  summarise(N = n(),.groups = "drop") %>%
  group_by(Treatment) %>%
  mutate(
    Percentage = N / sum(N) * 100
  )


p3_density<- ggplot(LOD_detection,
                   aes(x = Treatment, y = Percentage, fill = Sample_LOD)) +
  geom_col(width = 0.53) +scale_y_continuous(breaks = seq(0, 100, 20),expand = c(0, 0)) +
  scale_fill_manual(values = c( "Above LOD" = "#E6D5F0","Below LOD" = "#5B189A")) +
  labs(
    x = "Density",
    y = "Samples (%)",
    fill = "Limit of Detection",
    title = "LOD across treatments"
  ) +
  theme_bw() 
p3_density

###2.4.4) combine plot -----------------
Combined_plot <-  p1_density | (p2_density / p3_density) +
  plot_layout(widths = c(1, 1))

#png("output/density.png", width=10, height=6, units="in", res=600)
Combined_plot
dev.off()


##2.5) corrected data-----------------
###2.5.1)volume corrected plot--------------
head(data)

Data_no_outliers <- outlier %>%
  filter(!is.na(Ct), Potential_outlier == FALSE, `Filtered volume` > 0) %>% 
  mutate(Ct_per_mL = Ct / `Filtered volume`)


Sample_means <- Data_no_outliers %>%
  group_by(Treatment, Sample) %>%
  summarise(
    Mean_Ct_mL = mean(Ct_per_mL, na.rm = TRUE),
    Detections = sum(!is.na(Ct_per_mL)),
    .groups = "drop"
  )

Sample_means$Treatment <- factor(
  Sample_means$Treatment,
  levels = c("D", "D1", "D2", "D3", "D5", "D10", "D20"))

p5_density <- ggplot(Sample_means,aes(x = Treatment, y = Mean_Ct_mL)) +
   geom_boxplot( outlier.shape = NA, size = 0.8) +
  
  geom_jitter(aes(colour = factor(Detections)),
    size = 2.0,alpha = 0.8,width = 0.08,height = 0) +
  
  labs( x = "Time", y = "Mean Ct/mL",colour = "Detections",
        title = "Density Volume corrected") +
  scale_colour_manual( values = c("1" = "#38BDF8", "2" = "#2563EB","3" = "#172554"),
                       name = "Detections")+
  theme_bw()+
  theme(
    axis.text.x = element_text(
      hjust = 1)) 

p5_density


### 2.5.2) dry weight corrected-------------
names(data)

#correct by dry wght.lv

str(data)
outlier$dry.wght.lv<- as.numeric(outlier$dry.wght.lv)
outlier$dry.wght.flt<- as.numeric(outlier$dry.wght.flt)
outlier$larvae_mg<- (outlier$dry.wght.lv - outlier$dry.wght.flt)#calculate the dry weight of the larvae


Data_no_outliers <- outlier %>%
  filter(!is.na(Ct), !is.na(larvae_mg),!is.na(Potential_outlier),
    Potential_outlier == FALSE,!is.na(`Filtered volume`), `Filtered volume` > 0
  ) %>%mutate(
    Ct_per_mL_mg = Ct /( `Filtered volume` *larvae_mg))


 Sample_means <- Data_no_outliers %>%
           group_by(Treatment, Sample) %>%
           summarise(
             Mean_Ct_mL_mg = mean(Ct_per_mL_mg, na.rm = TRUE),
             Detections = sum(!is.na(Ct_per_mL_mg)),
             .groups = "drop"
           )
 Sample_means<- Sample_means[Sample_means$Treatment != "D", ]#remove the blank for the test
 #the blanks get extremely high values, because the difference in filter weight is so minor
p6_density <- ggplot(Sample_means,aes(x = Treatment, y = Mean_Ct_mL_mg)) +
   geom_boxplot( outlier.shape = NA, size = 0.8) +
   
   geom_jitter(aes(colour = factor(Detections)),
               size = 2.0,alpha = 0.8,width = 0.08,height = 0) +
   
   labs( x = "Time", y = "Mean Ct/mL/mg",colour = "Detections",
         title = "Density Volume corrected") +
   scale_colour_manual( values = c("1" = "#38BDF8", "2" = "#2563EB","3" = "#172554"),
                        name = "Detections")+
   theme_bw()+
   theme(
     axis.text.x = element_text(
       hjust = 1)) 
p6_density

##2.6) model -------------------------
names(Data_no_outliers)

#calculate the copy number first 
Data_no_outliers <- Data_no_outliers %>%
  mutate(
    Copy_number = 10^((Ct - intercept) / slope)) 


#set up the model 
# Use identical observations for all models
model_data <- Data_no_outliers %>%
  drop_na(Copy_number, nbr.live.lv, larvae_mg, `Filtered volume`, nbr.lv)

model_data$dead.lv <- model_data$nbr.lv - model_data$nbr.live.lv
# Fit candidate models
M1 <- lm(Copy_number~ nbr.live.lv, data = model_data)


M2 <- lm(Copy_number ~ larvae_mg, data = model_data)

M3 <- lm(Copy_number ~ nbr.live.lv + larvae_mg,
         data = model_data)

M4 <- lm(Copy_number ~ nbr.live.lv + larvae_mg + `Filtered volume`,
         data = model_data)

M5 <- lm(Copy_number ~ nbr.live.lv + `Filtered volume`,
         data = model_data)

M6 <- lm(Copy_number~dead.lv , data= model_data)
# Compare models
model_comparison <- tibble(
  Model = c("M1: Abundance",
            "M2: Biomass",
            "M3: Abundance + Biomass",
            "M4: Full model",
            "M5: Abundance + Volume", 
            "M6: Dead larvae"),
  AIC = c(AIC(M1), AIC(M2), AIC(M3), AIC(M4), AIC(M5), AIC(M6)),
  BIC = c(BIC(M1), BIC(M2), BIC(M3), BIC(M4), BIC(M5), BIC(M6)),
  R_squared = c(
    summary(M1)$r.squared,
    summary(M2)$r.squared,
    summary(M3)$r.squared,
    summary(M4)$r.squared,
    summary(M5)$r.squared, 
    summary(M6)$r.squared
  ),
  Adjusted_R2 = c(
    summary(M1)$adj.r.squared,
    summary(M2)$adj.r.squared,
    summary(M3)$adj.r.squared,
    summary(M4)$adj.r.squared,
    summary(M5)$adj.r.squared, 
    summary(M6)$adj.r.squared
  )
) %>%
  arrange(AIC)

print(model_comparison)


#the more larvae, the lower the ct value 
#does it make sense to use this? 
#if it is just either 1 or 0 
ggplot(model_data,
       aes(x = nbr.live.lv, y = Copy_number)) +
  geom_point(colour = "#2563EB",size = 2.5,alpha = 0.75) +
  geom_smooth(method = "lm",colour = "#172554",fill = "#93C5FD", se = TRUE) +
  labs(x = "Number of living larvae",y = "Copy number" ) +
  theme_classic()





### second experiment 
#3) timeseries -------------------------

##3.1) get data---------------------------

data2_raw <- read_excel("eDNA data/City Invaders Lab Detection Dataset.xlsx", sheet = "eDNA screening_Time Series Exp")
data2_raw

##3.2) clean up -----------------
##Replace those with 0 values (no ct) with NA- To not skew the plot

data2 <- data2_raw %>%
  mutate(Detection = ifelse(Ct == 0, "0", "1"),
         Ct = na_if(Ct, 0))

## Outlier removal

outlier2 <- data2 %>%
  group_by(Treatment, Sample) %>%
  mutate(
    Q1 = quantile(Ct, 0.25, na.rm = TRUE),
    Q3 = quantile(Ct, 0.75, na.rm = TRUE),
    IQR_value = IQR(Ct, na.rm = TRUE),
    Lower_limit = Q1 - 1.5 * IQR_value,
    Upper_limit = Q3 + 1.5 * IQR_value,
    Potential_outlier = if_else(
      is.na(Ct),
      NA,
      Ct < Lower_limit | Ct > Upper_limit
    )
  ) %>%
  ungroup()


outlier2 %>%
  filter(Potential_outlier == TRUE)

data2_clean<- outlier2 %>%
  filter(Potential_outlier == FALSE)


## Calculating the means of the samples before plotting

means2 <- data2_clean %>%
  group_by(Treatment, Sample) %>%
  summarise(
    Mean_Ct = if (all(is.na(Ct))) NA_real_ else mean(Ct, na.rm = TRUE),
    Detections = sum(!is.na(Ct)),
    .groups = "drop"
  )



##3.3) plot--------

###3.3.1) overview-----------------
means2$Treatment <- factor(means2$Treatment,
                                  levels = c("D10.d2", "D10.d4", "D10.d6", "D10.d8",
                                             "D10.d10", "D10+12h", "D10+24h","D10+48h","D10+72h",
                                             "D10+96h"))

p1_time<- ggplot(means2,aes(x = Treatment, y = Mean_Ct)) +
  
  geom_boxplot(outlier.shape = NA, size = 0.8) +
  geom_hline( yintercept = 35.95,linetype = "dashed",colour = "black",
linewidth = 0.7) +
  
  annotate( "text",x = Inf,y = 35.95,
    label = "LOD",hjust = 1.2,vjust = -0.5,size = 3.5) +
  
  geom_jitter(aes(colour = factor(Detections)), size = 2.5,
    alpha = 0.8,width = 0.08) +
  
  stat_summary(fun = mean,geom = "crossbar",
    width = 0.3,colour = "red",linewidth = 0.3 ) +
  
  scale_colour_manual( values = c("1" = "#38BDF8", "2" = "#2563EB","3" = "#172554"),
    name = "Detections"
  ) +
  
  labs(x = "Time",
    y = "Ct-value",title = "Time series Experiment") +
  
  theme_bw() +
  
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

p1_time



### 3.3.2.) Percent detections----------------------
Sample_detection2 <- data2_clean %>%
  group_by(Treatment, Sample) %>%
  summarise(
    Sample_detection = if_else(
      any(Detection == 1, na.rm = TRUE),
      "Detection",
      "Non-detection"
    ),
    .groups = "drop"
  )

Treatment_detection2 <- Sample_detection2 %>%
  group_by(Treatment, Sample_detection) %>%
  summarise(
    N = n(),
    .groups = "drop"
  ) %>%
  group_by(Treatment) %>%
  mutate(
    Percentage = N / sum(N) * 100
  )


p2_time<- ggplot(Treatment_detection2,
   aes(x = Treatment, y = Percentage, fill = Sample_detection)) +
  
  geom_bar(stat = "identity", width = 0.53) +
  
  scale_y_continuous(breaks = seq(0, 100, 20),expand = c(0, 0)) +
  scale_fill_manual(values = c( "Detection" = "#5B189A","Non-detection" = "#E6D5F0"
    )) +
  
  labs( x = "Time",
    y = "Samples (%)",fill = "Sample Detection status",
    title = "Detection frequency across treatments"
  ) +
  
  theme_bw() +
  theme( panel.grid = element_blank(),panel.border = element_rect(
      colour = "black",fill = NA,linewidth = 0.8),
    axis.text.x = element_text( angle = 45,hjust = 1)
  )

p2_time


### 3.3.3)  values below LOD--------------
Sample_LOD2 <- data2_clean %>%
  group_by(Treatment, Sample) %>%
  summarise(
    Sample_LOD = case_when(
      all(is.na(Below_LOD)) ~ NA_character_,
      all(Below_LOD[!is.na(Below_LOD)] == 1) ~ "Below LOD",
      TRUE ~ "Above LOD"
    ),
    .groups = "drop"
  )

LOD_detection2 <- Sample_LOD2 %>%
  filter(!is.na(Sample_LOD)) %>%
  group_by(Treatment, Sample_LOD) %>%
  summarise(
    N = n(),
    .groups = "drop"
  ) %>%
  group_by(Treatment) %>%
  mutate(
    Percentage = N / sum(N) * 100
  )



p3_time <- ggplot(LOD_detection2,
                    aes(x = Treatment, y = Percentage, fill = Sample_LOD)) +
  geom_col(width = 0.53) +
  scale_y_continuous(
    breaks = seq(0, 100, 20),
    expand = c(0, 0)
  ) +
  scale_fill_manual(
    values = c(
      "Above LOD" = "#E6D5F0",
      "Below LOD" = "#5B189A"
    )
  ) +
  labs(
    x = "Time",
    y = "Samples (%)",
    fill = "Limit of Detection",
    title = "LOD across treatments"
  ) +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.8
    ),
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

p3_time

### 3.3.4) combine plot -----------------
Combined_plot2 <- p1_time /
  (p2_time| p3_time) +
  plot_layout(
    heights = c(3.0, 1.5),
    widths = c(0.8, 1)
  )

#png("output/timeseries.png", width=10, height=6, units="in", res=600)
Combined_plot2
dev.off()




##3.4) corrected data-----------------
###3.4.1) volume corrected time series plot-------------------

Data_no_outliers2 <- outlier2 %>%
  filter(!is.na(Ct), Potential_outlier == FALSE, `Filtered volume` > 0) %>% # <-- Prevents Inf!
  mutate(Ct_per_mL = Ct / `Filtered volume`)


Sample_means2 <- Data_no_outliers2 %>%
  group_by(Treatment, Sample) %>%
  summarise(
    Mean_Ct_mL = mean(Ct_per_mL, na.rm = TRUE),
    Detections = sum(!is.na(Ct_per_mL)),
    .groups = "drop"
  )

Sample_means2$Treatment <- factor(
  Sample_means2$Treatment,
  levels = c("D10.d2", "D10.d4", "D10.d6", "D10.d8",
             "D10.d10", "D10+12h", "D10+24h","D10+48h","D10+72h",
             "D10+96h"))

### 3.4.2) plot ---------------
p4_time <- ggplot(Sample_means2,
                   aes(x = Treatment, y = Mean_Ct_mL)) +
  
geom_boxplot(outlier.shape = NA,size = 0.8) +
  
  geom_jitter(
    aes(colour = factor(Detections)),
    size = 2.0,
    alpha = 0.8,
    width = 0.08,
    height = 0
  ) +
  
  labs(
    x = "Time",
    y = "Mean Ct/mL",
    colour = "Detections",
    title = "Time series Experiment"
  ) +
  scale_colour_manual( values = c("1" = "#38BDF8", "2" = "#2563EB","3" = "#172554"),
                       name = "Detections")+
  theme_bw()+
  theme(axis.text.x = element_text( angle = 45,hjust = 1)) 

p4_time

##3.5) corrected data-----------------
###3.5.1)volume corrected plot--------------
head(data2)

Data_no_outliers2 <- outlier2 %>%
  filter(!is.na(Ct), Potential_outlier == FALSE, `Filtered volume` > 0) %>% 
  mutate(Ct_per_mL = Ct / `Filtered volume`)


Sample_means2 <- Data_no_outliers2 %>%
  group_by(Treatment, Sample) %>%
  summarise(
    Mean_Ct_mL = mean(Ct_per_mL, na.rm = TRUE),
    Detections = sum(!is.na(Ct_per_mL)),
    .groups = "drop"
  )

Sample_means2$Treatment <-  factor(means2$Treatment,
                             levels = c("D10.d2", "D10.d4", "D10.d6", "D10.d8",
                          "D10.d10", "D10+12h", "D10+24h","D10+48h","D10+72h",
                                  "D10+96h"))

p5_time <- ggplot(Sample_means2,aes(x = Treatment, y = Mean_Ct_mL)) +
  geom_boxplot( outlier.shape = NA, size = 0.8) +
  
  geom_jitter(aes(colour = factor(Detections)),
              size = 2.0,alpha = 0.8,width = 0.08,height = 0) +
  
  labs( x = "Time", y = "Mean Ct/mL",colour = "Detections",
        title = "Density Volume corrected") +
  scale_colour_manual( values = c("1" = "#38BDF8", "2" = "#2563EB","3" = "#172554"),
                       name = "Detections")+
  theme_bw()+
  theme(
    axis.text.x = element_text(
      hjust = 1)) 

p5_time


### 3.5.2) dry weight corrected-------------
names(data2)

#correct by dry wght.lv

str(data2)
outlier2$dry.wght.lv<- as.numeric(outlier2$dry.wght.lv)
outlier2$dry.wght.flt<- as.numeric(outlier2$dry.wght.flt)
outlier2$larvae_mg<- (outlier2$dry.wght.lv - outlier2$dry.wght.flt)#calculate the dry weight of the larvae


Data_no_outliers2 <- outlier2 %>%
  filter(!is.na(Ct), !is.na(larvae_mg),!is.na(Potential_outlier),
         Potential_outlier == FALSE,!is.na(`Filtered volume`), `Filtered volume` > 0
  ) %>%mutate(
    Ct_per_mL_mg = Ct /( `Filtered volume` *larvae_mg))

names(Data_no_outliers2)

Sample_means2 <- Data_no_outliers2 %>%
  group_by(Treatment, Sample, larvae_mg,nbr.lv, Treatment_numeric, nbr.live.lv, `Filtered volume` ) %>%
  summarise(
    Mean_Ct = mean(Ct), 
    Mean_Ct_mL_mg = mean(Ct_per_mL_mg, na.rm = TRUE),
    Detections = sum(!is.na(Ct_per_mL_mg)),
    .groups = "drop"
  )

#the blanks get extremely high values, because the difference in filter weight is so minor
p6_time <- ggplot(Sample_means2,aes(x = Treatment, y = Mean_Ct_mL_mg)) +
  geom_boxplot( outlier.shape = NA, size = 0.8) +
  
  geom_jitter(aes(colour = factor(Detections)),
              size = 2.0,alpha = 0.8,width = 0.08,height = 0) +
  
  labs( x = "Time", y = "Mean Ct/mL/mg",colour = "Detections",
        title = "Density Volume corrected") +
  scale_colour_manual( values = c("1" = "#38BDF8", "2" = "#2563EB","3" = "#172554"),
                       name = "Detections")+
  theme_bw()+
  theme(
    axis.text.x = element_text(
      hjust = 1)) 
p6_time

#this is cool - the fresher the lower the Ct 
#which means, DNA wird schnell zersetzt 

##3.6) model -------------------------
names(Sample_means2)

#calculate the copy number first 
Sample_means2 <- Sample_means2 %>%
  mutate(
    Copy_number = 10^((Mean_Ct - intercept) / slope)) 
summary(Sample_means2$Copy_number)

#set up the model 
# Use identical observations for all models
names(Sample_means2)


model_data2 <- Sample_means2 %>%
  drop_na(Copy_number, nbr.live.lv, larvae_mg, `Filtered volume`, nbr.lv, Treatment_numeric)

model_data2<- model_data2[model_data2$Sample != "CLE 072", ]

model_data2$dead.lv<- model_data2$nbr.lv - model_data2$nbr.live.lv

# Fit candidate models
M1.2 <- lm(Copy_number~ nbr.live.lv, data = model_data2)


M2.2 <- lm(Copy_number ~ larvae_mg, data = model_data2)

M3.2 <- lm(Copy_number ~ nbr.live.lv + larvae_mg,
         data = model_data2)

M4.2 <- lm(Copy_number ~ nbr.live.lv + larvae_mg + `Filtered volume`,
         data = model_data2)

M5.2 <- lm(Copy_number ~ nbr.live.lv + `Filtered volume`,
         data = model_data2)

M6.2 <- lm(Copy_number~Treatment_numeric , data= model_data2)

M7.2 <- lm(Copy_number~dead.lv, data=model_data2)
# Compare models
model_comparison2 <- tibble(
  Model = c("M1: Abundance",
            "M2: Biomass",
            "M3: Abundance + Biomass",
            "M4: Full model",
            "M5: Abundance + Volume", 
            "M6: Time", 
            "M7:Dead larvae"),
  AIC = c(AIC(M1.2), AIC(M2.2), AIC(M3.2), AIC(M4.2), AIC(M5.2), AIC(M6.2), AIC(M7.2)),
  BIC = c(BIC(M1.2), BIC(M2.2), BIC(M3.2), BIC(M4.2), BIC(M5.2), BIC(M6.2), BIC(M7.2)),
  R_squared = c(
    summary(M1.2)$r.squared,
    summary(M2.2)$r.squared,
    summary(M3.2)$r.squared,
    summary(M4.2)$r.squared,
    summary(M5.2)$r.squared, 
    summary(M6.2)$r.squared, 
    summary(M7.2)$r.squared
  ),
  Adjusted_R2 = c(
    summary(M1.2)$adj.r.squared,
    summary(M2.2)$adj.r.squared,
    summary(M3.2)$adj.r.squared,
    summary(M4.2)$adj.r.squared,
    summary(M5.2)$adj.r.squared, 
    summary(M6.2)$adj.r.squared, 
    summary(M7.2)$adj.r.squared
  )
) %>%
  arrange(AIC)

print(model_comparison2)


#the more larvae, the lower the ct value 
#does it make sense to use this? 
#if it is just either 1 or 0 
ggplot(model_data2,
       aes(x = larvae_mg, y = Copy_number)) +
  geom_point(aes(col=Treatment),size = 2.5,alpha = 0.75) +
  geom_smooth(method = "lm",colour = "#172554",fill = "#93C5FD", se = TRUE) +
  labs(x = "Biomass",y = "Copy number" ) +
  theme_classic()


# 3.7) PCA ------------------
#does this even make sense? 
#what else could be done ?
#just the summary of the single models? 
str(Sample_means2)

#just get the numeric columns 
pca_data<- Sample_means2[c(3: 7)]

pca <- PCA(
  pca_data,
  scale.unit = TRUE,
  graph = FALSE
)


pca_scores <- as.data.frame(pca$ind$coord) %>%
  mutate(
    Treatment = pca_data$Treatment_numeric,
    Sample = Sample_means2$Sample[complete.cases(
      Sample_means2[, c(
        "Copy_number", "nbr.live.lv", "nbr.lv",
        "larvae_mg", "Filtered volume", "Treatment_numeric"
      )]
    )]
  )


#4) Full model output ---------------
# create one overview plot 

## 4.1) copy paste models from before ---------


M1.2 <- lm(Copy_number~ nbr.live.lv, data = model_data2)

M2.2 <- lm(Copy_number ~ larvae_mg, data = model_data2)

M6.2 <- lm(Copy_number~Treatment_numeric , data= model_data2)

M7.2 <- lm(Copy_number~ dead.lv, data= model_data2)



#these seem to be the best models 

## 4.2) create a dataframe with the results ----------------
#create a list of all the models
models <- list(  "Abundance (No larvae)" = M1.2,
  "Dry weight of the larvae" = M2.2,
  "Time spend in the water" = M6.2,
  "Dead larvae" = M7.2)

#create a dataframe for the plot 
effect_results <- data.frame(Model = names(models), R2 = sapply(models, function(x) summary(x)$r.squared)
) %>%
  mutate( Effect_size = R2 / (1 - R2),Effect = case_when(
      Effect_size < 0.02 ~ "Negligible",
      Effect_size < 0.15 ~ "Small",
      Effect_size < 0.35 ~ "Medium",
      TRUE ~ "Large"))

print(effect_results)

## 4.3) plot ---------------------------
p1_model<- ggplot(effect_results,aes(x = Effect_size,y = reorder(Model, Effect_size),
           fill = Effect)) +
  
  geom_col(width = 0.65) +
  
  geom_text(aes(label = round(Effect_size, 3)),
    hjust = -0.2, size = 4) +
  
  scale_fill_manual(
    values = c("Negligible" = "#BDBDBD","Small" = "#91B9B0","Medium" = "#397D78",
      "Large" = "#D17A45" )) +
  
  geom_vline(
    xintercept = c(0.02, 0.15, 0.35),
    linetype = "dashed",
    color = "grey50"
  ) +
  
  labs(
    title = "Effect size comparison  - Time series",
    x = "Cohen's f²",
    y = NULL,
    fill = "Effect size"
  ) +
  
  theme_classic(base_size = 13) +
  
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "bottom"
  )
p1_model


## 4.4) density model ---------


M1 <- lm(Copy_number~ nbr.live.lv, data = model_data)


M2 <- lm(Copy_number ~ larvae_mg, data = model_data)

M6 <- lm(Copy_number~dead.lv , data= model_data)

M5 <- lm(Copy_number ~ `Filtered volume`,data = model_data)



#these seem to be the best models 

## 4.5) create a dataframe with the results ----------------
#create a list of all the models
models <- list(  "Abundance (No larvae)" = M1,
                 "Dry weight of the larvae" = M2,
                 "Number of dead larvae" = M6,
                 "Filtered Volume" = M5)

#create a dataframe for the plot 
effect_results <- data.frame(Model = names(models), R2 = sapply(models, function(x) summary(x)$r.squared)
) %>%
  mutate( Effect_size = R2 / (1 - R2),Effect = case_when(
    Effect_size < 0.02 ~ "Negligible",
    Effect_size < 0.15 ~ "Small",
    Effect_size < 0.35 ~ "Medium",
    TRUE ~ "Large"))

print(effect_results)

## 4.6) plot ---------------------------
p2_model<- ggplot(effect_results,aes(x = Effect_size,y = reorder(Model, Effect_size),
                                     fill = Effect)) +
  
  geom_col(width = 0.65) +
  
  geom_text(aes(label = round(Effect_size, 3)),
            hjust = -0.2, size = 4) +
  
  scale_fill_manual(
    values = c("Negligible" = "#BDBDBD","Small" = "#91B9B0","Medium" = "#397D78",
               "Large" = "#D17A45" )) +
  
  geom_vline(
    xintercept = c(0.02, 0.15, 0.35),
    linetype = "dashed",
    color = "grey50"
  ) +
  
  labs(
    title = "Effect size comparison  - Density",
    x = "Cohen's f²",
    y = NULL,
    fill = "Effect size"
  ) +
  
  theme_classic(base_size = 13) +
  
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "bottom"
  )
p2_model


##4.7) combine plot -----------------

Combined_plot3 <-  p2_model+ p1_model
#png("output/effectsize.png", res=600, units="in", width=16, height=8)
Combined_plot3
dev.off()
#this is super cool 
#if the larvae stay just in the water for a short time and some die eventually
#those shed more DNA
#but if it gets longer, these effects become less important 
#because DNA gets degraded anyway
