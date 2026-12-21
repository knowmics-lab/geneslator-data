process.ncbi.data <- function(ncbi.data,species,speciesdb.name)
{
  ncbi.data <- ncbi.data[,c("GeneID","Symbol","LocusTag","Symbol_from_nomenclature_authority","type_of_gene","description","Full_name_from_nomenclature_authority","Synonyms","dbXrefs")]
  colnames(ncbi.data) <- c("ENTREZID","UNOFFICIAL SYMBOL","LOCUS","SYMBOL","GENETYPE","UNOFFICIAL GENENAME","GENENAME","ALIAS","ENSEMBL")
  ncbi.data <- ncbi.data[ncbi.data$`UNOFFICIAL SYMBOL`!="NEWENTRY",]
  ncbi.data[ncbi.data$SYMBOL=="NA" | ncbi.data$SYMBOL=="-","SYMBOL"] <- NA
  ncbi.data[ncbi.data$LOCUS=="NA" | ncbi.data$LOCUS=="-","LOCUS"] <- NA
  ncbi.data[ncbi.data$GENETYPE=="NA" | ncbi.data$GENETYPE=="-","GENETYPE"] <- NA
  ncbi.data[ncbi.data$GENENAME=="NA" | ncbi.data$GENENAME=="-","GENENAME"] <- NA
  ncbi.data[ncbi.data$ALIAS=="NA" | ncbi.data$ALIAS=="-","ALIAS"] <- NA
  ncbi.data[ncbi.data$ENTREZID=="NA" | ncbi.data$ENTREZID=="-","ENTREZID"] <- NA
  ncbi.data[ncbi.data$ENSEMBL=="NA" | ncbi.data$ENSEMBL=="-","ENSEMBL"] <- NA
  ncbi.data$SYMBOL <- apply(ncbi.data,1,function(row){
    ifelse(is.na(row["SYMBOL"]),row["UNOFFICIAL SYMBOL"],row["SYMBOL"])
  })
  ncbi.data$GENENAME <- apply(ncbi.data,1,function(row){
    ifelse(is.na(row["GENENAME"]),row["UNOFFICIAL GENENAME"],row["GENENAME"])
  })
  ncbi.data$`UNOFFICIAL SYMBOL` <- NULL
  ncbi.data$`UNOFFICIAL GENENAME` <- NULL
  if(!is.null(speciesdb.name)){
    for(db.name in speciesdb.name){
      ncbi.data[[db.name]] <- sapply(ncbi.data$ENSEMBL,function(x){
        if(is.na(x)) {
          return(NA)
        } else {
          list.ids <- unlist(strsplit(x,"\\|"))
          res <- paste0(sub(paste0(db.name,":"),"",list.ids[grep(paste0("^",db.name,":"),list.ids,ignore.case=T)],
                      ignore.case=T), collapse="|")
          return(ifelse(res=="",NA,res))
        }
      })
    }
  }
  if(species %in% c("Fly","Worm","Arabidopsis")){
    ncbi.data$ENSEMBL <- ncbi.data[[speciesdb.name]]
  } else {
    ncbi.data$ENSEMBL <- sapply(ncbi.data$ENSEMBL,function(x){
      if(is.na(x)) {
        return(NA)
      } else {
        list.ids <- unlist(strsplit(x,"\\|"))
        filtered.ids <- list.ids[grep("^Ensembl.*:|^FungiDB.*:",list.ids,ignore.case=T)]
        res <- paste0(gsub(".*:","",filtered.ids,ignore.case=T), collapse="|")
        return(ifelse(res=="",NA,res))
      }
    })
  }
  ncbi.data$ALIAS <- apply(ncbi.data,1,function(row){
    ifelse(is.na(row["ALIAS"]),row["SYMBOL"],paste0(row["ALIAS"],"|",row["SYMBOL"]))
  })
  ncbi.data$ENTREZID <- as.character(ncbi.data$ENTREZID)
  if(!is.null(speciesdb.name)){
    ncbi.data <- ncbi.data[,c("SYMBOL","ALIAS","LOCUS","GENETYPE","GENENAME","ENTREZID","ENSEMBL",speciesdb.name)]
  } else {
    ncbi.data <- ncbi.data[,c("SYMBOL","ALIAS","LOCUS","GENETYPE","GENENAME","ENTREZID","ENSEMBL")]
  }
  if(species=="Rice"){
    #Fix symbols removing "Os" or "OS-" or "OS_" prefixes
    ncbi.data$SYMBOL <- ifelse(grepl("^Os[-_]?[A-Za-z]|^OS[-_]",ncbi.data$SYMBOL),
      gsub("^Os[-_]?|^OS[-_]","",ncbi.data$SYMBOL),ncbi.data$SYMBOL)
  }
  if(species=="Arabidopsis"){
    ncbi.data <- ncbi.data %>% group_by(SYMBOL,GENENAME) %>% summarise(across(everything(),function(x){
      unique.info <- unique(unlist(strsplit(as.character(x),"\\|")))
      res <- paste0(unique.info[!is.na(unique.info)],collapse="|")
      ifelse(res=="",NA,res)
    }),.groups="drop")
  } else {
    ncbi.data <- ncbi.data %>% group_by(SYMBOL) %>% summarise(across(everything(),function(x){
      unique.info <- unique(unlist(strsplit(as.character(x),"\\|")))
      res <- paste0(unique.info[!is.na(unique.info)],collapse="|")
      ifelse(res=="",NA,res)
    }))
  }
  if(species=="Arabidopsis"){
    colnames(ncbi.data)[!colnames(ncbi.data) %in% c("SYMBOL","GENENAME")] <- paste0(colnames(ncbi.data)[!colnames(ncbi.data) %in% c("SYMBOL","GENENAME")]," NCBI")
  } else {
    colnames(ncbi.data)[!colnames(ncbi.data) %in% c("SYMBOL")] <- paste0(colnames(ncbi.data)[!colnames(ncbi.data) %in% c("SYMBOL")]," NCBI")
  }
  return(as.data.frame(ncbi.data))
}

process.ncbi.archive.data <- function(ncbi.archive.data,global.ncbi.discontinued.data,species,speciesdb.name)
{
  ncbi.archive.data <- ncbi.archive.data[,c("GeneID","Discontinued_GeneID","Discontinued_Symbol")]
  
  #Process data about replaced IDs
  ncbi.replaced.data <- ncbi.archive.data[ncbi.archive.data$GeneID!="-",]
  ncbi.replaced.data$GeneID <- as.integer(ncbi.replaced.data$GeneID)
  colnames(ncbi.replaced.data) <- c("ENTREZID","ENTREZIDOLD","SYMBOL")
  ncbi.replaced.data <- ncbi.replaced.data %>% group_by(ENTREZID) %>% summarise(across(everything(),function(x){
    unique.info <- unique(unlist(strsplit(as.character(x),"\\|")))
    res <- paste0(unique.info[!is.na(unique.info)],collapse="|")
    ifelse(res=="",NA,res)
  }))
  ncbi.replaced.data$ENTREZID <- as.character(ncbi.replaced.data$ENTREZID)
  ncbi.replaced.data$ENTREZIDOLD <- as.character(ncbi.replaced.data$ENTREZIDOLD)
  colnames(ncbi.replaced.data)[colnames(ncbi.replaced.data)!="ENTREZID"] <- paste0(colnames(ncbi.replaced.data)[colnames(ncbi.replaced.data)!="ENTREZID"]," ARCHIVE")
  
  #Process data about discontinued IDs
  if(nrow(global.ncbi.discontinued.data)>0){
    ncbi.discontinued.data <- global.ncbi.discontinued.data[global.ncbi.discontinued.data$ENTREZIDOLD %in% ncbi.archive.data$Discontinued_GeneID,]
    if(!is.null(speciesdb.name)){
      for(db.name in speciesdb.name){
        ncbi.discontinued.data[[db.name]] <- sapply(ncbi.discontinued.data$ExtIds,function(x){
          if(is.na(x)) {
            return(NA)
          } else {
            list.ids <- unlist(strsplit(x,"\\|"))
            res <- paste0(sub(paste0(db.name,":"),"",list.ids[grep(paste0("^",db.name,":"),list.ids,ignore.case=T)],
                        ignore.case=T), collapse="|")
            return(ifelse(res=="",NA,res))
          }
        })
      }
    }
    if(species %in% c("Fly","Worm","Arabidopsis")){
      ncbi.discontinued.data$ENSEMBL <- ncbi.discontinued.data[[speciesdb.name]]
    } else {
      ncbi.discontinued.data$ENSEMBL <- sapply(ncbi.discontinued.data$ExtIds,function(x){
        if(is.na(x)) {
          return(NA)
        } else {
          list.ids <- unlist(strsplit(x,"\\|"))
          filtered.ids <- list.ids[grep("^Ensembl.*:|^FungiDB.*:",list.ids,ignore.case=T)]
          res <- paste0(gsub(".*:","",filtered.ids,ignore.case=T), collapse="|")
          return(ifelse(res=="",NA,res))
        }
      })
    }
    if(nrow(ncbi.discontinued.data)>0){
      ncbi.discontinued.data$ALIAS <- apply(ncbi.discontinued.data,1,function(row){
        if(is.na(row[["ALIAS"]])){
          row[["SYMBOL"]]
        } else {
          list.ids <- unique(c(strsplit(row[["ALIAS"]],"\\|")[[1]],row[["SYMBOL"]]))
          paste0(list.ids,collapse = "|")
        }
      })
    }
    if(!is.null(speciesdb.name)){
      ncbi.discontinued.data <- ncbi.discontinued.data[,c("SYMBOL","ALIAS","LOCUS","GENETYPE","GENENAME","ENTREZIDOLD","ENSEMBL",speciesdb.name)]
    } else {
      ncbi.discontinued.data <- ncbi.discontinued.data[,c("SYMBOL","ALIAS","LOCUS","GENETYPE","GENENAME","ENTREZIDOLD","ENSEMBL")]
    }
  } else {
    if(!is.null(speciesdb.name)){
      ncbi.discontinued.data <- data.frame(matrix(nrow=0,ncol=7+length(speciesdb.name)))
      colnames(ncbi.discontinued.data) <- c("SYMBOL","ALIAS","LOCUS","GENETYPE","GENENAME","ENTREZIDOLD","ENSEMBL",speciesdb.name)
    } else {
      ncbi.discontinued.data <- data.frame(matrix(nrow=0,ncol=7))
      colnames(ncbi.discontinued.data) <- c("SYMBOL","ALIAS","LOCUS","GENETYPE","GENENAME","ENTREZIDOLD","ENSEMBL")
    }
  }
  if(species=="Rice"){
    #Fix symbols removing "Os" or "OS-" or "OS_" prefixes
    ncbi.discontinued.data$SYMBOL <- ifelse(grepl("^Os[-_]?[A-Za-z]|^OS[-_]",ncbi.discontinued.data$SYMBOL),
                               gsub("^Os[-_]?|^OS[-_]","",ncbi.discontinued.data$SYMBOL),ncbi.discontinued.data$SYMBOL)
  }
  if(species=="Arabidopsis"){
    ncbi.discontinued.data <- ncbi.discontinued.data %>% group_by(SYMBOL,GENENAME) %>% summarise(across(everything(),function(x){
      unique.info <- unique(unlist(strsplit(as.character(x),"\\|")))
      res <- paste0(unique.info[!is.na(unique.info)],collapse="|")
      ifelse(res=="",NA,res)
    }),.groups = "drop")
  } else {
    ncbi.discontinued.data <- ncbi.discontinued.data %>% group_by(SYMBOL) %>% summarise(across(everything(),function(x){
      unique.info <- unique(unlist(strsplit(as.character(x),"\\|")))
      res <- paste0(unique.info[!is.na(unique.info)],collapse="|")
      ifelse(res=="",NA,res)
    }))
  }
  ncbi.discontinued.data$ENTREZIDOLD <- as.character(ncbi.discontinued.data$ENTREZIDOLD)
  colnames(ncbi.discontinued.data)[colnames(ncbi.discontinued.data)!="SYMBOL"] <- paste0(colnames(ncbi.discontinued.data)[colnames(ncbi.discontinued.data)!="SYMBOL"]," ARCHIVE")
  
  list.res <- list(as.data.frame(ncbi.replaced.data),as.data.frame(ncbi.discontinued.data))
  return(list.res)
}

process.ensembl.data <- function(ensembl.data,speciesdb.name,ncbi.data,hcop.data,species,species.taxid,is.archive)
{
  #Reconcile gene symbols with NCBI gene symbol data
  colnames(ensembl.data) <- c("ALIAS ENS","GENETYPE","ENSEMBL","GENENAME")
  ensembl.data <- ensembl.data[!is.na(ensembl.data$ENSEMBL),]
  ensembl.data[startsWith(ensembl.data$ENSEMBL,"ENSRNA"),"ENSEMBL"] <- NA
  ensembl.data <- ensembl.data[!is.na(ensembl.data$ENSEMBL),]
  #Fix Ensembl IDs in Rice
  if(species=="Rice"){
    ensembl.data$ENSEMBL <- ifelse(startsWith(ensembl.data$ENSEMBL,"OS"),
      paste0(substr(ensembl.data$ENSEMBL,1,1),tolower(substr(ensembl.data$ENSEMBL,2,nchar(ensembl.data$ENSEMBL)))),
      ensembl.data$ENSEMBL)
  }
  #Fix Ensembl IDs in BlackCottonwood
  if(species=="BlackCottonwood"){
    ensembl.data$ENSEMBL <- gsub("\\.v[0-9].*$","",ensembl.data$ENSEMBL)
  }
  map.ens.ids.to.symbol <- map.keys.to.values(ncbi.data,ensembl.data$ENSEMBL,"SYMBOL","ENSEMBL NCBI")
  colnames(map.ens.ids.to.symbol) <- c("ENSEMBL","ALIAS NCBI")
  ensembl.data <- merge(ensembl.data,map.ens.ids.to.symbol,all.x=T)
  ensembl.data$SYMBOL <- ifelse(is.na(ensembl.data$`ALIAS NCBI`),ensembl.data$`ALIAS ENS`,ensembl.data$`ALIAS NCBI`)
  ensembl.data$ALIAS <- merge.single.column(ensembl.data,"ALIAS",single.val=F)
  ensembl.data$`ALIAS NCBI` <- NULL
  ensembl.data$`ALIAS ENS` <- NULL
  ensembl.data <- ensembl.data[,c("SYMBOL","ALIAS","GENETYPE","GENENAME","ENSEMBL")]
  
  #Fix symbols from HGNC in Zebrafish
  if(species=="Zebrafish"){
    ensembl.data[grep("HGNC",ensembl.data$GENENAME),"SYMBOL"] <- tolower(ensembl.data[grep("HGNC",ensembl.data$GENENAME),"SYMBOL"])
  }
  #Double check with NCBI entrez ids (only in zebrafish)
  if(species=="Zebrafish"){
    #Get Entrez Ids from HCOP
    hcop.data <- unique(hcop.data[hcop.data$ortholog_species==species.taxid,c("ortholog_species_entrez_gene","ortholog_species_ensembl_gene")])
    colnames(hcop.data) <- c("ENTREZID HCOP","ENSEMBL")
    hcop.data <- hcop.data[hcop.data$`ENTREZID HCOP` !="-" & hcop.data$ENSEMBL!="-",]
    ensembl.data <- merge(ensembl.data,hcop.data,all.x=T)
    #Get Entrez Ids from NCBI
    ensembl.data[["ENTREZID ENSEMBL"]] <- unname(sapply(ensembl.data$GENENAME,function(x){
      if(grepl("Source:NCBI",x)){
        gsub("\\]","",strsplit(x,"Acc:")[[1]][2])
      } else {
        NA
      }
    }))
    #Get Entrez Ids from ZFIN
    ensembl.data[["ZFIN"]] <- unname(sapply(ensembl.data$GENENAME,function(x){
      if(grepl(paste0("Source:",speciesdb.name),x)){
        gsub("\\]","",strsplit(x,"Acc:")[[1]][2])
      } else {
        NA
      }
    }))
    ncbi.data.special <- ncbi.data[,c("ENTREZID NCBI",paste0(speciesdb.name," NCBI"))] %>% separate_rows(all_of(c(paste0(speciesdb.name," NCBI"))),sep="\\|")
    colnames(ncbi.data.special) <- c("ENTREZID NCBI",speciesdb.name)
    ncbi.data.special <- ncbi.data.special[!is.na(ncbi.data.special[[speciesdb.name]]),]
    ensembl.data <- merge(ensembl.data,ncbi.data.special,all.x=T)
    ensembl.data[[speciesdb.name]] <- NULL
    #Merge Entrez Ids columns from HCOP, NCBI and ZFIN
    ensembl.data$ENTREZID <- merge.single.column(ensembl.data,"ENTREZID",single.val=T)
    ensembl.data$`ENTREZID HCOP` <- NULL
    ensembl.data$`ENTREZID ENSEMBL` <- NULL
    ensembl.data$`ENTREZID NCBI` <- NULL
    #Perform double check
    ensembl.data <- double.check.symbols(ensembl.data,ncbi.data,"ENTREZID","NCBI",is.archive)
    colnames(ensembl.data)[colnames(ensembl.data)=="ENTREZID"] <- "ENTREZIDOLD"
    ensembl.data <- double.check.symbols(ensembl.data,ncbi.data,"ENTREZIDOLD","NCBI",is.archive)
    ensembl.data$ENTREZIDOLD <- NULL
  }
  
  list.desc <- strsplit(as.character(ensembl.data$GENENAME)," \\[Source")
  ensembl.data$GENENAME <- unlist(lapply(list.desc,function(x)x[1]))
  list.ncbi.symbols <- ncbi.data$SYMBOL
  if(species=="Yeast"){
    ensembl.data[is.na(ensembl.data$SYMBOL) & (ensembl.data$ENSEMBL %in% list.ncbi.symbols | startsWith(ensembl.data$ENSEMBL,"Y")),"SYMBOL"] <- ensembl.data[is.na(ensembl.data$SYMBOL) & (ensembl.data$ENSEMBL %in% list.ncbi.symbols | startsWith(ensembl.data$ENSEMBL,"Y")),"ENSEMBL"]
  }
  if(species=="Fly"){
    ensembl.data <- ensembl.data[ensembl.data$GENETYPE!="transposable_element",]
  }
  if(species=="Human"){
    ensembl.data <- ensembl.data[!startsWith(ensembl.data$ENSEMBL,"LRG_"),]
  }
  if(species=="Arabidopsis"){
    ensembl.data[is.na(ensembl.data$SYMBOL) & ensembl.data$ENSEMBL %in% list.ncbi.symbols,"SYMBOL"] <- ensembl.data[is.na(ensembl.data$SYMBOL) & ensembl.data$ENSEMBL %in% list.ncbi.symbols,"ENSEMBL"]
    ensembl.data[!is.na(ensembl.data$SYMBOL) & startsWith(ensembl.data$SYMBOL,"ath-"),"SYMBOL"] <- gsub("ath-","",ensembl.data[!is.na(ensembl.data$SYMBOL) & startsWith(ensembl.data$SYMBOL,"ath-"),"SYMBOL"])
  }
  if(species=="TurquoiseKillifish"){
    sel.mask <- !is.na(ensembl.data$SYMBOL) & ensembl.data$SYMBOL==toupper(ensembl.data$SYMBOL) & 
      !grepl(".*\\.",ensembl.data$SYMBOL) & !startsWith(ensembl.data$SYMBOL,"LOC") & 
      !startsWith(ensembl.data$SYMBOL,"OTTDARG")
    ensembl.data[sel.mask,"SYMBOL"] <- tolower(ensembl.data[sel.mask,"SYMBOL"])
  }
  if(species=="TropicalClawedFrog"){
    sel.mask <- !is.na(ensembl.data$SYMBOL) & ensembl.data$SYMBOL==toupper(ensembl.data$SYMBOL) & 
      !grepl(".*\\.",ensembl.data$SYMBOL) & !startsWith(ensembl.data$SYMBOL,"LOC") & 
      !startsWith(ensembl.data$SYMBOL,"XB") & !startsWith(ensembl.data$SYMBOL,"MGC")
    ensembl.data[sel.mask,"SYMBOL"] <- tolower(ensembl.data[sel.mask,"SYMBOL"])
  }
  if(is.null(speciesdb.name)){
    ensembl.data$ENSEMBL <- gsub("gene-","",ensembl.data$ENSEMBL)
  }
  
  #Fill symbol and alias information, if needed
  ensembl.data <- as.data.frame(ensembl.data %>% separate_rows(all_of(c("SYMBOL")),sep="\\|"))
  ensembl.data <- ensembl.data[!is.na(ensembl.data$SYMBOL),]
  if(nrow(ensembl.data)>0){
    if(species=="Zebrafish"){
      ensembl.data[grepl("^loc[0-9]+",ensembl.data$SYMBOL),"SYMBOL"] <- toupper(ensembl.data[grepl("^loc[0-9]+",ensembl.data$SYMBOL),"SYMBOL"])
    }
    if(species=="Rapeseed"){
      #Make gene symbols upper case for Rapeseed 
      ensembl.data[!is.na(ensembl.data$SYMBOL) & startsWith(ensembl.data$SYMBOL,"Bna"),"SYMBOL"] <- toupper(
        ensembl.data[!is.na(ensembl.data$SYMBOL) & startsWith(ensembl.data$SYMBOL,"Bna"),"SYMBOL"])
    }
    ensembl.data$ALIAS <- apply(ensembl.data,1,function(row){
      if(is.na(row[["ALIAS"]])){
        row[["SYMBOL"]]
      } else {
        list.ids <- unique(c(strsplit(row[["ALIAS"]],"\\|")[[1]],row[["SYMBOL"]]))
        paste0(list.ids,collapse = "|")
      }
    })
    if(species %in% c("Fly","Worm","Arabidopsis") & !is.archive){
      ensembl.data[[speciesdb.name]] <- ensembl.data$ENSEMBL
    }
    if(species=="Rice"){
      #Fix symbols removing "Os" or "OS-" or "OS_" prefixes
      ensembl.data$SYMBOL <- ifelse(grepl("^Os[-_]?[A-Za-z0-9]|^OS[-_]",ensembl.data$SYMBOL),gsub("^Os[-_]?|^OS[-_]","",ensembl.data$SYMBOL),ensembl.data$SYMBOL)
    }
    if(species=="Arabidopsis"){
      ensembl.data <- ensembl.data %>% group_by(SYMBOL,GENENAME) %>% summarise(across(everything(),function(x){
        unique.info <- unique(unlist(strsplit(x,"\\|")))
        res <- paste0(sort(unique.info[!is.na(unique.info)]),collapse="|")
        ifelse(res=="",NA,res)
      }),.groups = "drop")
      if(!is.archive){
        ensembl.data <- ensembl.data[,c("SYMBOL","ALIAS","GENETYPE","GENENAME","ENSEMBL",speciesdb.name)]
      } else {
        ensembl.data <- ensembl.data[,c("SYMBOL","ALIAS","GENETYPE","GENENAME","ENSEMBL")]
      }
      colnames(ensembl.data)[colnames(ensembl.data)!="SYMBOL" & colnames(ensembl.data)!="GENENAME"] <- paste0(colnames(ensembl.data)[colnames(ensembl.data)!="SYMBOL" & colnames(ensembl.data)!="GENENAME"]," ENSEMBL")
    } else {
      ensembl.data <- ensembl.data %>% group_by(SYMBOL) %>% summarise(across(everything(),function(x){
        unique.info <- unique(unlist(strsplit(x,"\\|")))
        res <- paste0(sort(unique.info[!is.na(unique.info)]),collapse="|")
        ifelse(res=="",NA,res)
      }))
      if(species %in% c("Fly","Worm") & !is.archive){
        ensembl.data <- ensembl.data[,c("SYMBOL","ALIAS","GENETYPE","GENENAME","ENSEMBL",speciesdb.name)]
      } else {
        ensembl.data <- ensembl.data[,c("SYMBOL","ALIAS","GENETYPE","GENENAME","ENSEMBL")]
      }
      colnames(ensembl.data)[colnames(ensembl.data)!="SYMBOL"] <- paste0(colnames(ensembl.data)[colnames(ensembl.data)!="SYMBOL"]," ENSEMBL")
    }
  }
  return(as.data.frame(ensembl.data))
}

process.ensembl.grch37.data <- function(ensembl.archive.data)
{
  colnames(ensembl.archive.data) <- c("ENSEMBLOLD ARCHIVE","GENETYPE ARCHIVE","SYMBOL")
  ensembl.archive.data <- ensembl.archive.data[!is.na(ensembl.archive.data$SYMBOL),]
  ensembl.archive.data <- ensembl.archive.data %>% group_by(SYMBOL) %>% summarise(across(everything(),function(x){
    unique.info <- unique(unlist(strsplit(x,"\\|")))
    res <- paste0(sort(unique.info[!is.na(unique.info)]),collapse="|")
    ifelse(res=="",NA,res)
  }))
  ensembl.archive.data[["ALIAS ARCHIVE"]] <- ensembl.archive.data$SYMBOL
  ensembl.archive.data[["GENENAME ARCHIVE"]] <- NA
  ensembl.archive.data <- ensembl.archive.data[,c("SYMBOL","ALIAS ARCHIVE","GENETYPE ARCHIVE","GENENAME ARCHIVE","ENSEMBLOLD ARCHIVE")]
  return(as.data.frame(ensembl.archive.data))
}

process.uniprot.data <- function(uniprot.data,species,speciesdb.name)
{
  #Replace VEuPathDB and BioCyc columns with the name of the subDB
  sub.db.names <- sub(":.*$","",uniprot.data[uniprot.data$V2 %in% c("BioCyc","VEuPathDB"),"V3"])
  uniprot.data[uniprot.data$V2 %in% c("BioCyc","VEuPathDB"),"V2"] <- sub.db.names
  uniprot.data[uniprot.data$V2 %in% unique(sub.db.names),"V3"] <- sub("^.*:","",uniprot.data[uniprot.data$V2 %in% unique(sub.db.names),"V3"])
  #Filter requested columns
  col.pattern <- "^Gene_Name$|^GeneID$|^Ensembl$|^EnsemblGenome$|^Ensembl_PRO$|"
  col.pattern <- paste0(col.pattern,"^EnsemblGenome_PRO$|^Ensembl_TRS$|^EnsemblGenome_TRS$|^RefSeq$|^RefSeq_NT$")
  if(!is.null(speciesdb.name)){
    col.pattern <- paste0(col.pattern,"|",paste0(paste0("^",speciesdb.name,"$"),collapse="|"))
  }
  uniprot.data <- uniprot.data[grep(col.pattern,uniprot.data$V2,ignore.case=T),c("V1","V2","V3")]
  #Remove version from Ensembl gene IDs and RefSeq IDs
  uniprot.data$V3 <- ifelse(startsWith(uniprot.data$V3,"ENS"),sub("\\.[0-9]+$","",uniprot.data$V3),uniprot.data$V3)
  if(species=="BlackCottonwood"){
    uniprot.data$V3 <- ifelse(startsWith(uniprot.data$V2,"EnsemblGenome"),sub("\\.v[0-9].*$","",uniprot.data$V3),uniprot.data$V3)
  }
  if("RefSeq" %in% uniprot.data$V2 || "RefSeq_NT" %in% uniprot.data$V2){
    uniprot.data[startsWith(uniprot.data$V2,"RefSeq"),"V3"] <- sub("\\.[0-9]+$","",uniprot.data[startsWith(uniprot.data$V2,"RefSeq"),"V3"])
  }
  uniprot.data <- as.data.frame(pivot_wider(uniprot.data, names_from = V2, values_from = V3, 
                  values_fn = ~ paste(.x, collapse = "|")))
  colnames(uniprot.data)[colnames(uniprot.data)=="V1"] <- "UNIPROT"
  colnames(uniprot.data)[colnames(uniprot.data) %in% c("Ensembl","EnsemblGenome")] <- "ENSEMBL"
  colnames(uniprot.data)[colnames(uniprot.data)=="GeneID"] <- "ENTREZID"
  colnames(uniprot.data)[colnames(uniprot.data)=="Gene_Name"] <- "SYMBOL"
  colnames(uniprot.data)[colnames(uniprot.data) %in% c("Ensembl_PRO","EnsemblGenome_PRO")] <- "ENSEMBLPROT"
  colnames(uniprot.data)[colnames(uniprot.data) %in% c("Ensembl_TRS","EnsemblGenome_TRS")] <- "ENSEMBLTRANS"
  colnames(uniprot.data)[colnames(uniprot.data)=="RefSeq_NT"] <- "REFSEQTRANS"
  colnames(uniprot.data)[colnames(uniprot.data)=="RefSeq"] <- "REFSEQPROT"
  colnames(uniprot.data) <- toupper(colnames(uniprot.data))
  if(species=="TurquoiseKillifish"){
    sel.mask <- !is.na(uniprot.data$SYMBOL) & uniprot.data$SYMBOL==toupper(uniprot.data$SYMBOL) & 
      !grepl(".*\\.",uniprot.data$SYMBOL) & !startsWith(uniprot.data$SYMBOL,"LOC") & 
      !startsWith(uniprot.data$SYMBOL,"OTTDARG")
    uniprot.data[sel.mask,"SYMBOL"] <- tolower(uniprot.data[sel.mask,"SYMBOL"])
  }
  if(species=="TropicalClawedFrog"){
    sel.mask <- !is.na(uniprot.data$SYMBOL) & uniprot.data$SYMBOL==toupper(uniprot.data$SYMBOL) & 
      !grepl(".*\\.",uniprot.data$SYMBOL) & !startsWith(uniprot.data$SYMBOL,"LOC") & 
      !startsWith(uniprot.data$SYMBOL,"XB") & !startsWith(uniprot.data$SYMBOL,"MGC")
    uniprot.data[sel.mask,"SYMBOL"] <- tolower(uniprot.data[sel.mask,"SYMBOL"])
  }
  if("ENSEMBL" %in% colnames(uniprot.data)){
    uniprot.data <- uniprot.data %>% separate_rows(all_of(c("ENSEMBL")),sep="\\|")
    uniprot.data$ENSEMBL <- ifelse(is.na(uniprot.data$ENSEMBL),NA,ifelse(startsWith(uniprot.data$ENSEMBL,"ENS"),
                              sub("\\.[0-9]+$","",uniprot.data$ENSEMBL),uniprot.data$ENSEMBL))
  } else {
    uniprot.data$ENSEMBL <- NA
  }
  if("ENTREZID" %in% colnames(uniprot.data)){
    uniprot.data <- uniprot.data %>% separate_rows(all_of(c("ENTREZID")),sep="\\|")
  } else {
    uniprot.data$ENTREZID <- NA
  }
  if(!is.null(speciesdb.name)){
    for(db.name in speciesdb.name){
      if(db.name %in% colnames(uniprot.data)){
        uniprot.data <- uniprot.data %>% separate_rows(all_of(c(db.name)),sep="\\|")
      } else {
        uniprot.data[[db.name]] <- NA
      }
    }
  }
  uniprot.data <- as.data.frame(uniprot.data %>% separate_rows(all_of(c("SYMBOL")),sep="\\|"))
  colnames(uniprot.data)[colnames(uniprot.data)=="SYMBOL"] <- "SYMBOL UNIPROT"
  return(uniprot.data)
}

process.speciesdb.data <- function(speciesdb.data,species)
{
  if(species=="Human"){
    speciesdb.data <- process.hgnc.data(speciesdb.data)
  } else if(species=="Mouse") {
    speciesdb.data <- process.mgi.data(speciesdb.data)
  } else if(species=="Rat") {
    speciesdb.data <- process.rgd.data(speciesdb.data)
  } else if(species=="Yeast") {
    speciesdb.data <- process.sgd.data(speciesdb.data)
  } else if(species=="Worm") {
    speciesdb.data <- process.wormbase.data(speciesdb.data)
  } else if(species=="Fly") {
    speciesdb.data <- process.flybase.data(speciesdb.data)
  } else if(species=="Zebrafish") {
    speciesdb.data <- process.zfin.data(speciesdb.data)
  } else if(species=="Arabidopsis") {
    speciesdb.data <- process.tair.data(speciesdb.data)
  } else if(species %in% c("AfricanClawedFrog","TropicalClawedFrog")){
    speciesdb.data <- process.xenbase.data(speciesdb.data)
  } else if(species %in% c("Macaque","Dog","Cattle","Pig","Chimpanzee","Horse")){
    speciesdb.data <- process.vgnc.data(speciesdb.data)
  } else if(species=="Chicken"){
    speciesdb.data <- process.cgnc.data(speciesdb.data)
  } else if(species=="FissionYeast"){
    speciesdb.data <- process.pombase.data(speciesdb.data)
  } else if(species=="HoneyBee"){
    speciesdb.data <- process.beebase.data(speciesdb.data)
  } else if(species=="Rice"){
    speciesdb.data <- process.rap.data(speciesdb.data)
  } else if(species=="Maize"){
    speciesdb.data <- process.maizegdb.data(speciesdb.data)
  } else if(species=="SocialAmoeba"){
    speciesdb.data <- process.dictybase.data(speciesdb.data)
  } else if(species=="Candida"){
    speciesdb.data <- process.cgd.data(speciesdb.data)
  } else if(species=="GoldenStaph"){
    speciesdb.data <- process.aureowiki.data(speciesdb.data)
  } else if(species=="BlackCottonwood"){
    speciesdb.data <- process.pgnc.data(speciesdb.data)
  }
  return(speciesdb.data)
}

process.hgnc.data <- function(speciesdb.data)
{
  speciesdb.data <- speciesdb.data[,c("symbol","locus_group","name","alias_symbol","hgnc_id")]
  colnames(speciesdb.data) <- c("SYMBOL","GENETYPE SPECIAL","GENENAME SPECIAL","ALIAS SPECIAL","HGNC SPECIAL")
  speciesdb.data$`ALIAS SPECIAL` <- ifelse(is.na(speciesdb.data$`ALIAS SPECIAL`),speciesdb.data$SYMBOL,paste0(speciesdb.data$`ALIAS SPECIAL`,"|",speciesdb.data$SYMBOL))
  speciesdb.data <- speciesdb.data %>% group_by(SYMBOL) %>% summarise(across(everything(),function(x){
    unique.info <- unique(x)
    res <- paste0(unique.info[!is.na(unique.info)],collapse="|")
    ifelse(res=="",NA,res)
  }))
  return(speciesdb.data)
}

process.mgi.data <- function(speciesdb.data)
{
  speciesdb.data <- speciesdb.data[speciesdb.data$`Marker Type` %in% c("Gene","Pseudogene"),]
  speciesdb.data <- speciesdb.data[,c("Marker Symbol","Marker Synonyms (pipe-separated)","Feature Type","Marker Name","MGI Accession ID")]
  colnames(speciesdb.data) <- c("SYMBOL","ALIAS SPECIAL","GENETYPE SPECIAL","GENENAME SPECIAL","MGI SPECIAL")
  speciesdb.data[speciesdb.data==""] <- NA
  speciesdb.data <- speciesdb.data[!is.na(speciesdb.data$SYMBOL),]
  speciesdb.data$`ALIAS SPECIAL` <-ifelse(is.na(speciesdb.data$`ALIAS SPECIAL`),speciesdb.data$SYMBOL,paste0(speciesdb.data$`ALIAS SPECIAL`,"|",speciesdb.data$SYMBOL))
  speciesdb.data <- speciesdb.data %>% group_by(SYMBOL) %>% summarise(across(everything(),function(x){
    unique.info <- unique(x)
    res <- paste0(unique.info[!is.na(unique.info)],collapse="|")
    ifelse(res=="",NA,res)
  }))
  return(as.data.frame(speciesdb.data))
}

process.rgd.data <- function(speciesdb.data)
{
  speciesdb.data <- speciesdb.data[,c("SYMBOL","OLD_SYMBOL","GENE_TYPE","NAME","GENE_RGD_ID")]
  colnames(speciesdb.data) <- c("SYMBOL","ALIAS SPECIAL","GENETYPE SPECIAL","GENENAME SPECIAL","RGD SPECIAL")
  speciesdb.data <- speciesdb.data[!startsWith(speciesdb.data$SYMBOL,"ENSRNOG"),]
  speciesdb.data <- speciesdb.data %>% separate_rows("ALIAS SPECIAL", sep = ";")
  speciesdb.data <- speciesdb.data %>% group_by(SYMBOL) %>% summarise(across(everything(),function(x){
    unique.info <- unique(x)
    res <- paste0(unique.info[!is.na(unique.info)],collapse="|")
    ifelse(res=="",NA,res)
  }))
  speciesdb.data$`GENETYPE SPECIAL` <- apply(speciesdb.data,1,function(row){
    if(is.na(row[["GENETYPE SPECIAL"]])){
      return(NA)
    } else {
      unique.info <- strsplit(row[["GENETYPE SPECIAL"]],"\\|")[[1]]
      return(unique.info[length(unique.info)])
    }
  })
  speciesdb.data$`ALIAS SPECIAL` <- apply(speciesdb.data,1,function(row){
    ifelse(is.na(row["ALIAS SPECIAL"]),row["SYMBOL"],paste0(row["ALIAS SPECIAL"],"|",row["SYMBOL"]))
  })
  return(as.data.frame(speciesdb.data))
}

process.sgd.data <- function(speciesdb.data)
{
  speciesdb.data$dbxref <- gsub("SGD:","",speciesdb.data$dbxref)
  speciesdb.data[!is.na(speciesdb.data$so_term_name) & speciesdb.data$so_term_name=="protein_coding_gene","so_term_name"] <- "protein-coding"
  speciesdb.data$GENENAME <- unlist(lapply(speciesdb.data$Alias,function(alias){
    res <- alias[grepl("^[[:lower:]]+$|( )+", alias)]
    ifelse(length(res)==0,NA,res[which.max(nchar(res))])
  }))
  speciesdb.data$ALIAS <- unlist(lapply(speciesdb.data$Alias,function(alias){
    res <- alias[!grepl("^[[:lower:]]+$|( )+", alias)]
    ifelse(length(res)==0,NA,paste0(res,collapse="|"))
  }))
  speciesdb.data$ALIAS <- apply(speciesdb.data,1,function(row){
    ifelse(is.na(row[["ALIAS"]]),row[["Name"]],paste0(row[["ALIAS"]],"|",row[["Name"]]))
  })
  speciesdb.data$gene <- ifelse(is.na(speciesdb.data$gene),speciesdb.data$Name,speciesdb.data$gene)
  speciesdb.data <- speciesdb.data[,c("gene","ALIAS","so_term_name","GENENAME","dbxref")]
  colnames(speciesdb.data) <- c("SYMBOL","ALIAS SPECIAL","GENETYPE SPECIAL","GENENAME SPECIAL","SGD SPECIAL")
  return(as.data.frame(speciesdb.data))
}

process.wormbase.data <- function(speciesdb.data)
{
  #Create gene annotation table
  speciesdb.data <- do.call(rbind, lapply(speciesdb.data$data, function(rec) {
    bge <- rec$basicGeneticEntity
    #Extract Wormbase IDs
    wb.id <- gsub("^WB:","",bge$primaryId)
    #Extract aliases
    alias <- if (is.null(bge$synonyms) || length(bge$synonyms) == 0) {
      rec$symbol
    } else {
      paste(c(bge$synonyms,rec$symbol), collapse = "|")
    }
    data.frame("SYMBOL"=ifelse(is.null(rec$symbol),NA,rec$symbol),"ALIAS SPECIAL"=alias,
      "WORMBASE SPECIAL"=ifelse(is.null(wb.id),NA,wb.id),check.names = F)
  }))
  #Remove genes with no symbol
  speciesdb.data <- speciesdb.data[!is.na(speciesdb.data$SYMBOL),]
  #Group info by gene symbol
  speciesdb.data <- speciesdb.data %>% group_by(SYMBOL) %>% summarise(across(everything(),function(x){
    unique.info <- unique(unlist(strsplit(x,"\\|")))
    res <- paste0(sort(unique.info[!is.na(unique.info)]),collapse="|")
    ifelse(res=="",NA,res)
  }))
  #Copy Wormbase IDs to Ensembl column
  speciesdb.data[["ENSEMBL SPECIAL"]] <- speciesdb.data[["WORMBASE SPECIAL"]]
  return(as.data.frame(speciesdb.data))
}

process.flybase.data <- function(speciesdb.data)
{
  speciesdb.data <- speciesdb.data[,c("V1","V3","V4","V5","V6")]
  colnames(speciesdb.data) <- c("SYMBOL","FLYBASE SPECIAL","FLYBASE ALT SPECIAL","ALIAS SPECIAL","ALIAS ALT SPECIAL")
  speciesdb.data$`FlyBase SPECIAL` <- apply(speciesdb.data,1,function(row){
    if(is.na(row[["FLYBASE ALT SPECIAL"]])){
      row[["FLYBASE SPECIAL"]]
    } else {
      paste0(paste0(strsplit(row[["FLYBASE ALT SPECIAL"]],",")[[1]],collapse="|"),"|",row[["FLYBASE SPECIAL"]])
    }
  })
  speciesdb.data$`ALIAS SPECIAL` <- apply(speciesdb.data,1,function(row){
    list.alias <- row[["ALIAS SPECIAL"]]
    if(!is.na(row[["ALIAS ALT SPECIAL"]])){
      list.alias <- c(list.alias,strsplit(row[["ALIAS ALT SPECIAL"]],",")[[1]])
    }
    list.alias <- unique(c(list.alias,row[["SYMBOL"]]))
    paste0(list.alias,collapse="|")
  })
  speciesdb.data[["ENSEMBL SPECIAL"]] <- speciesdb.data[["FLYBASE SPECIAL"]]
  speciesdb.data <- speciesdb.data[,c("SYMBOL","ALIAS SPECIAL","ENSEMBL SPECIAL","FLYBASE SPECIAL")]
  return(as.data.frame(speciesdb.data))
}

process.zfin.data <- function(speciesdb.data)
{
  speciesdb.data$ALIAS <- unlist(lapply(speciesdb.data$Alias,function(alias){
    alias.names <- alias[!startsWith(alias,"ENSDARG") & !startsWith(alias,"ENSDARP") & !startsWith(alias,"NM_") & !startsWith(alias,"NR_")
                         & !startsWith(alias,"NP_") & !startsWith(alias,"XM_") & !startsWith(alias,"XR_") & !startsWith(alias,"XP_")]
    alias.names <- alias.names[!grepl("[ ]+",alias.names)]
    ifelse(length(alias.names)==0,NA,paste0(alias.names,collapse="|"))
  }))
  speciesdb.data$ALIAS <- ifelse(is.na(speciesdb.data$ALIAS),speciesdb.data$Name,paste0(speciesdb.data$ALIAS,"|",speciesdb.data$Name))
  speciesdb.data$GENENAME <- unlist(lapply(speciesdb.data$full_name,function(gene.name){
    ifelse(length(gene.name)==0,NA,paste0(gene.name,collapse=","))
  }))
  speciesdb.data$SYMBOL <- speciesdb.data$Name
  speciesdb.data[grepl("^loc[0-9]+",speciesdb.data$SYMBOL),"SYMBOL"] <- toupper(speciesdb.data[grepl("^loc[0-9]+",speciesdb.data$SYMBOL),"SYMBOL"])
  speciesdb.data$GENETYPE <- speciesdb.data$so_term_name
  speciesdb.data$ENSEMBL <- unlist(lapply(speciesdb.data$Alias,function(alias){
    alias.names <- alias[startsWith(alias,"ENSDARG")]
    ifelse(length(alias.names)==0,NA,paste0(alias.names,collapse="|"))
  }))
  speciesdb.data$ZFIN <- unlist(lapply(speciesdb.data$secondaryIds,function(zfin.ids){
    zfin.ids <- zfin.ids[startsWith(zfin.ids,"ZDB-GENE")]
    ifelse(length(zfin.ids)==0,NA,paste0(zfin.ids,collapse="|"))
  }))
  speciesdb.data$ZFIN <- ifelse(is.na(speciesdb.data$ZFIN),speciesdb.data$ID,paste0(speciesdb.data$ID,"|",speciesdb.data$ZFIN))
  speciesdb.data <- speciesdb.data[,c("SYMBOL","ALIAS","GENETYPE","GENENAME","ZFIN","ENSEMBL")]
  colnames(speciesdb.data) <- c("SYMBOL","ALIAS SPECIAL","GENETYPE SPECIAL","GENENAME SPECIAL","ZFIN SPECIAL","ENSEMBL SPECIAL")
  return(as.data.frame(speciesdb.data))
}

process.tair.data <- function(speciesdb.data)
{
  speciesdb.data$GENENAME <- unlist(lapply(speciesdb.data$computational_description,function(gene.name){
    ifelse(length(gene.name)==0,NA,paste0(gene.name,collapse=","))
  }))
  speciesdb.data <- speciesdb.data[!is.na(speciesdb.data$symbol),]
  colnames(speciesdb.data)[colnames(speciesdb.data)=="locus_type"] <- "GENETYPE SPECIAL"
  speciesdb.data <- speciesdb.data[is.na(speciesdb.data$`GENETYPE SPECIAL`) | !speciesdb.data$`GENETYPE SPECIAL` %in% c("pre_trna","novel_transcribed_region"),]
  colnames(speciesdb.data)[colnames(speciesdb.data)=="symbol"] <- "SYMBOL"
  colnames(speciesdb.data)[colnames(speciesdb.data)=="ID"] <- "TAIR SPECIAL"
  speciesdb.data[["ENSEMBL SPECIAL"]] <- speciesdb.data[["TAIR SPECIAL"]]
  speciesdb.data <- speciesdb.data[,c("SYMBOL","GENETYPE SPECIAL","GENENAME","ENSEMBL SPECIAL","TAIR SPECIAL")]
  speciesdb.data <- speciesdb.data %>% group_by(SYMBOL,GENENAME) %>% summarise(across(everything(),function(x){
    unique.info <- unique(unlist(strsplit(x,"\\|")))
    res <- paste0(sort(unique.info[!is.na(unique.info)]),collapse="|")
    ifelse(res=="",NA,res)
  }),.groups = "drop")
  return(as.data.frame(speciesdb.data))
}

process.xenbase.data <- function(speciesdb.data)
{
  speciesdb.data <- speciesdb.data[,c("V3","V5","V4","V2")]
  colnames(speciesdb.data) <- c("SYMBOL","ALIAS","GENENAME","XENBASE")
  speciesdb.data[speciesdb.data==""] <- NA
  speciesdb.data <- speciesdb.data[!is.na(speciesdb.data$SYMBOL),]
  speciesdb.data$ALIAS <- ifelse(is.na(speciesdb.data$ALIAS),speciesdb.data$SYMBOL,
   paste0(speciesdb.data$ALIAS,"|",speciesdb.data$SYMBOL))
  speciesdb.data <- speciesdb.data %>% group_by(SYMBOL) %>% summarise(across(everything(),function(x){
    unique.info <- unique(unlist(strsplit(as.character(x),"\\|")))
    res <- paste0(unique.info[!is.na(unique.info)],collapse="|")
    ifelse(res=="",NA,res)
  }))
  colnames(speciesdb.data) <- c("SYMBOL","ALIAS SPECIAL","GENENAME SPECIAL","XENBASE SPECIAL")
  return(speciesdb.data)
}

process.vgnc.data <- function(speciesdb.data)
{
  speciesdb.data <- speciesdb.data[,c("symbol","locus_group","name","alias_symbol","vgnc_id")]
  colnames(speciesdb.data) <- c("SYMBOL","GENETYPE SPECIAL","GENENAME SPECIAL","ALIAS SPECIAL","VGNC SPECIAL")
  speciesdb.data$`ALIAS SPECIAL` <- ifelse(is.na(speciesdb.data$`ALIAS SPECIAL`),speciesdb.data$SYMBOL,paste0(speciesdb.data$`ALIAS SPECIAL`,"|",speciesdb.data$SYMBOL))
  speciesdb.data <- speciesdb.data %>% group_by(SYMBOL) %>% summarise(across(everything(),function(x){
    unique.info <- unique(x)
    res <- paste0(unique.info[!is.na(unique.info)],collapse="|")
    ifelse(res=="",NA,res)
  }))
  return(speciesdb.data)
}

process.cgnc.data <- function(speciesdb.data)
{
  speciesdb.data <- speciesdb.data[,c("V4","V5","V6","V1")]
  colnames(speciesdb.data) <- c("SYMBOL","GENENAME SPECIAL","ALIAS SPECIAL","CGNC SPECIAL")
  speciesdb.data$SYMBOL <- ifelse(is.na(speciesdb.data$SYMBOL),speciesdb.data$`ALIAS SPECIAL`,speciesdb.data$SYMBOL)
  speciesdb.data <- speciesdb.data[!is.na(speciesdb.data$SYMBOL),]
  speciesdb.data$`ALIAS SPECIAL` <- ifelse(is.na(speciesdb.data$`ALIAS SPECIAL`),speciesdb.data$SYMBOL,paste0(speciesdb.data$`ALIAS SPECIAL`,"|",speciesdb.data$SYMBOL))
  speciesdb.data <- speciesdb.data %>% group_by(SYMBOL) %>% summarise(across(everything(),function(x){
    unique.info <- unique(x)
    res <- paste0(unique.info[!is.na(unique.info)],collapse="|")
    ifelse(res=="",NA,res)
  }))
  return(speciesdb.data)
}

process.pombase.data <- function(speciesdb.data)
{
  speciesdb.data <- speciesdb.data[,c("gene_name","synonyms","gene_type","gene_systematic_id")]
  colnames(speciesdb.data) <- c("SYMBOL","ALIAS SPECIAL","GENETYPE SPECIAL","POMBASE SPECIAL")
  speciesdb.data$`ALIAS SPECIAL` <- gsub(",","|",speciesdb.data$`ALIAS SPECIAL`)
  speciesdb.data$SYMBOL <- ifelse(is.na(speciesdb.data$SYMBOL),ifelse(is.na(speciesdb.data$`ALIAS SPECIAL`),
    speciesdb.data$`ALIAS SPECIAL`,sub("\\|.*", "", speciesdb.data$`ALIAS SPECIAL`)),speciesdb.data$SYMBOL)
  speciesdb.data <- speciesdb.data[!is.na(speciesdb.data$SYMBOL),]
  ref.cols.alias <- c("SYMBOL","ALIAS SPECIAL")
  speciesdb.data$`ALIAS SPECIAL` <- apply(speciesdb.data,1,function(row){
    unique.info <- unname(unlist(sapply(ref.cols.alias,function(col){
      strsplit(as.character(row[col]),"\\|")
    })))
    unique.info <- unique(unique.info[!is.na(unique.info)])
    res <- paste0(unique.info,collapse="|")
    ifelse(res=="",NA,res)
  })
  speciesdb.data <- speciesdb.data %>% group_by(SYMBOL) %>% summarise(across(everything(),function(x){
    unique.info <- unique(x)
    res <- paste0(unique.info[!is.na(unique.info)],collapse="|")
    ifelse(res=="",NA,res)
  }))
  return(speciesdb.data)
}

process.beebase.data <- function(speciesdb.data)
{
  speciesdb.data[["BEEBASE SPECIAL"]] <- sapply(speciesdb.data$Dbxref,function(list.ids){
    if(length(list.ids)==0) {
      return(NA)
    } else {
      res <- paste0(sub("BEEBASE:","",list.ids[grep(paste0("^BEEBASE:"),list.ids,ignore.case=T)],
                        ignore.case=T), collapse="|")
      return(ifelse(res=="",NA,res))
    }
  })
  speciesdb.data <- speciesdb.data[,c("symbol_ncbi","gene_synonym","gene_biotype","BEEBASE SPECIAL")]
  colnames(speciesdb.data) <- c("SYMBOL","ALIAS SPECIAL","GENETYPE SPECIAL","BEEBASE SPECIAL")
  speciesdb.data <- speciesdb.data[!is.na(speciesdb.data$SYMBOL) & !is.na(speciesdb.data$`BEEBASE SPECIAL`),]
  speciesdb.data$`ALIAS SPECIAL` <- ifelse(is.na(speciesdb.data$`ALIAS SPECIAL`),speciesdb.data$SYMBOL,
                                 paste0(speciesdb.data$`ALIAS SPECIAL`,"|",speciesdb.data$SYMBOL))
  speciesdb.data <- speciesdb.data %>% group_by(SYMBOL) %>% summarise(across(everything(),function(x){
    unique.info <- unique(x)
    res <- paste0(unique.info[!is.na(unique.info)],collapse="|")
    ifelse(res=="",NA,res)
  }))
  return(speciesdb.data)
}

process.rap.data <- function(speciesdb.data)
{
  speciesdb.data <- speciesdb.data[,c("CGSNL Gene Symbol","Gene symbol synonym(s)","CGSNL Gene Name","RAP ID","MSU ID")]
  colnames(speciesdb.data) <- c("SYMBOL","ALIAS SPECIAL","GENENAME SPECIAL","RAP SPECIAL","MSU SPECIAL")
  speciesdb.data <- speciesdb.data[!is.na(speciesdb.data$`RAP SPECIAL`) | !is.na(speciesdb.data$`MSU SPECIAL`),]
  speciesdb.data[speciesdb.data=="_"] <- NA
  speciesdb.data[speciesdb.data=="-"] <- NA
  speciesdb.data$`ALIAS SPECIAL` <- sapply(speciesdb.data$`ALIAS SPECIAL`,function(x){
    if(is.na(x)) {
      return(NA)
    } else {
      list.ids <- unlist(strsplit(x,", "))
      list.ids <- unique(gsub("^Os[-_ ]?|^OS[-_]","",list.ids))
      res <- paste0(list.ids, collapse="|")
      return(ifelse(res=="",NA,res))
    }
  })
  speciesdb.data$SYMBOL <- ifelse(is.na(speciesdb.data$SYMBOL),gsub("\\|.*","",speciesdb.data$`ALIAS SPECIAL`),
                                  speciesdb.data$SYMBOL)
  speciesdb.data <- speciesdb.data[!is.na(speciesdb.data$SYMBOL),]
  speciesdb.data$`ALIAS SPECIAL` <- apply(speciesdb.data,1,function(row){
    ifelse(is.na(row["ALIAS SPECIAL"]),row["SYMBOL"],
      paste0(unique(c(unlist(strsplit(row["ALIAS SPECIAL"],"\\|")),row["SYMBOL"])),collapse="|"))
  })
  speciesdb.data$`RAP SPECIAL` <- sapply(speciesdb.data$`RAP SPECIAL`,function(x){
    if(is.na(x)) {
      return(NA)
    } else {
      list.ids <- unique(unlist(strsplit(x,"\\||/")))
      res <- paste0(list.ids, collapse="|")
      return(ifelse(res=="",NA,res))
    }
  })
  speciesdb.data$`MSU SPECIAL` <- sapply(speciesdb.data$`MSU SPECIAL`,function(x){
    if(is.na(x)) {
      return(NA)
    } else {
      list.ids <- unique(unlist(strsplit(x,", ")))
      res <- paste0(list.ids, collapse="|")
      return(ifelse(res=="",NA,res))
    }
  })
  #Fix symbols removing "Os" or "OS-" or "OS_" prefixes
  speciesdb.data$SYMBOL <- ifelse(grepl("^Os[A-Z]",speciesdb.data$SYMBOL),
    gsub("^Os","",speciesdb.data$SYMBOL),speciesdb.data$SYMBOL)
  speciesdb.data <- speciesdb.data %>% group_by(SYMBOL) %>% summarise(across(everything(),function(x){
    unique.info <- unique(unlist(strsplit(as.character(x),"\\|")))
    res <- paste0(unique.info[!is.na(unique.info)],collapse="|")
    ifelse(res=="",NA,res)
  }))
  return(speciesdb.data)
}

process.maizegdb.data <- function(speciesdb.data)
{
  speciesdb.data <- speciesdb.data[,c("V11","V12","V2")]
  colnames(speciesdb.data) <- c("SYMBOL","GENENAME SPECIAL","MAIZEGDB SPECIAL")
  speciesdb.data[speciesdb.data=="-"] <- NA
  speciesdb.data <- speciesdb.data[!is.na(speciesdb.data$SYMBOL) & !startsWith(speciesdb.data$SYMBOL,"Zm00") &
                                   !startsWith(speciesdb.data$SYMBOL,"ZM00"),]
  speciesdb.data <- speciesdb.data %>% group_by(SYMBOL) %>% summarise(across(everything(),function(x){
    unique.info <- unique(unlist(strsplit(as.character(x),"\\|")))
    res <- paste0(unique.info[!is.na(unique.info)],collapse="|")
    ifelse(res=="",NA,res)
  }))
  return(speciesdb.data)
}

process.dictybase.data <- function(speciesdb.data)
{
  colnames(speciesdb.data) <- c("DICTYBASE SPECIAL","SYMBOL","ALIAS SPECIAL","GENENAME SPECIAL")
  speciesdb.data <- speciesdb.data[!is.na(speciesdb.data$SYMBOL),]
  speciesdb.data[grep("_RTE|_ps|_TE",speciesdb.data$SYMBOL),"SYMBOL"] <- speciesdb.data[grep("_RTE|_ps|_TE",speciesdb.data$SYMBOL),"DICTYBASE SPECIAL"]
  speciesdb.data$`ALIAS SPECIAL` <- gsub(", ","|",speciesdb.data$`ALIAS SPECIAL`)
  speciesdb.data$`ALIAS SPECIAL` <- apply(speciesdb.data,1,function(row){
    if(is.na(row[["ALIAS SPECIAL"]])){
      row[["SYMBOL"]]
    } else {
      list.ids <- unique(c(strsplit(row[["ALIAS SPECIAL"]],"\\|")[[1]],row[["SYMBOL"]]))
      paste0(list.ids,collapse = "|")
    }
  })
  speciesdb.data <- speciesdb.data %>% group_by(SYMBOL) %>% summarise(across(everything(),function(x){
    unique.info <- unique(unlist(strsplit(as.character(x),"\\|")))
    res <- paste0(unique.info[!is.na(unique.info)],collapse="|")
    ifelse(res=="",NA,res)
  }))
  speciesdb.data <- speciesdb.data[,c("SYMBOL","ALIAS SPECIAL","GENENAME SPECIAL","DICTYBASE SPECIAL")]
  return(speciesdb.data)
}

process.cgd.data <- function(speciesdb.data)
{
  colnames(speciesdb.data) <- c("CGD SPECIAL","ENTREZID SPECIAL")
  speciesdb.data <- speciesdb.data %>% group_by(`ENTREZID SPECIAL`) %>% summarise(across(everything(),function(x){
    unique.info <- unique(unlist(strsplit(as.character(x),"\\|")))
    res <- paste0(unique.info[!is.na(unique.info)],collapse="|")
    ifelse(res=="",NA,res)
  }))
  return(speciesdb.data)
}

process.aureowiki.data <- function(speciesdb.data)
{
  speciesdb.data <- speciesdb.data[!is.na(speciesdb.data$symbol),]
  speciesdb.data$synonym <- apply(speciesdb.data,1,function(row){
    if(is.na(row[["synonym"]])){
      row[["symbol"]]
    } else {
      list.ids <- unique(c(strsplit(row[["synonym"]],"; ")[[1]],row[["symbol"]]))
      paste0(list.ids,collapse = "|")
    }
  })
  speciesdb.data <- speciesdb.data[,c("symbol","synonym","product","BioCyc","pan locus tag")]
  colnames(speciesdb.data) <- c("SYMBOL","ALIAS SPECIAL","GENENAME SPECIAL","BIOCYC SPECIAL","AUREOWIKI SPECIAL")
  speciesdb.data <- speciesdb.data %>% group_by(SYMBOL) %>% summarise(across(everything(),function(x){
    unique.info <- unique(unlist(strsplit(as.character(x),"\\|")))
    res <- paste0(unique.info[!is.na(unique.info)],collapse="|")
    ifelse(res=="",NA,res)
  }))
  return(speciesdb.data)
}

process.pgnc.data <- function(speciesdb.data)
{
  #Create gene annotation table
  speciesdb.data <- do.call(rbind, lapply(speciesdb.data, function(rec) {
    data.frame("SYMBOL"=ifelse(is.null(rec$gene_symbol_string),NA,rec$gene_symbol_string),
               "ALIAS SPECIAL"=ifelse(is.null(rec$alias_gene_symbol_string),NA,rec$alias_gene_symbol_string),
               "GENETYPE SPECIAL"=ifelse(is.null(rec$locus_type),NA,rec$locus_type),
               "GENENAME SPECIAL"=ifelse(is.null(rec$gene_name_string),NA,rec$gene_name_string),
               "ENSEMBL SPECIAL"=ifelse(is.null(rec$primary_id),NA,rec$primary_id),
               "PGNC SPECIAL"=ifelse(is.null(rec$pgnc_id),NA,rec$pgnc_id),check.names = F)
  }))
  speciesdb.data$`ALIAS SPECIAL` <- apply(speciesdb.data,1,function(row){
    if(is.na(row[["ALIAS SPECIAL"]])){
      row[["SYMBOL"]]
    } else {
      list.ids <- unique(c(strsplit(row[["ALIAS SPECIAL"]],"; ")[[1]],row[["SYMBOL"]]))
      paste0(list.ids,collapse = "|")
    }
  })
  speciesdb.data <- speciesdb.data %>% group_by(SYMBOL) %>% summarise(across(everything(),function(x){
    unique.info <- unique(unlist(strsplit(as.character(x),"\\|")))
    res <- paste0(unique.info[!is.na(unique.info)],collapse="|")
    ifelse(res=="",NA,res)
  }))
  return(speciesdb.data)
}

process.ncbi.orthologs.data <- function(global.ncbi.orthologs,species.taxid,taxonomy.table,annotation.data.list)
{
  #Filter data about the requested species
  ncbi.orthologs.ref <- global.ncbi.orthologs[global.ncbi.orthologs$`#tax_id` %in% species.taxid,]
  ncbi.orthologs.other <- global.ncbi.orthologs[global.ncbi.orthologs$`Other_tax_id` %in% species.taxid,]
  ncbi.orthologs <- data.frame("GeneID"=c(ncbi.orthologs.ref$GeneID,ncbi.orthologs.other$Other_GeneID),
                               "Other_tax_id"=c(ncbi.orthologs.ref$Other_tax_id,ncbi.orthologs.other$`#tax_id`),
                               "Other_GeneID"=c(ncbi.orthologs.ref$Other_GeneID,ncbi.orthologs.other$GeneID))
  if(nrow(ncbi.orthologs)>0){
    #Map ids to gene symbols
    ncbi.orthologs <- map.ortho.ids.to.symbol(annotation.data.list,ncbi.orthologs,species.taxid,taxonomy.table,"ENTREZID")
    #Reshape orthology data with one column for each species
    ncbi.orthologs <- reshape.orthology.data(ncbi.orthologs,species.taxid,taxonomy.table)
    colnames(ncbi.orthologs)[colnames(ncbi.orthologs)!="SYMBOL"] <- paste0(colnames(ncbi.orthologs)[colnames(ncbi.orthologs)!="SYMBOL"]," NCBI")
  }
  
  return(ncbi.orthologs)
}

process.ensembl.orthologs.data <- function(ensembl.orthologs,species.taxid,taxonomy.table,annotation.data.list)
{
  #Rename columns
  colnames(ensembl.orthologs) <- c("GeneID","Other_tax_id","Other_GeneID")
  #Check ensembl ids
  ensembl.orthologs$GeneID <- gsub("gene-","",ensembl.orthologs$GeneID)
  if(species=="Rice"){
    ensembl.orthologs$GeneID <- ifelse(startsWith(ensembl.orthologs$GeneID,"OS"),
                                   paste0(substr(ensembl.orthologs$GeneID,1,1),tolower(substr(ensembl.orthologs$GeneID,2,nchar(ensembl.orthologs$GeneID)))),
                                   ensembl.orthologs$GeneID)
  }
  if(species=="BlackCottonwood"){
    ensembl.orthologs$GeneID <- gsub("\\.v[0-9].*$","",ensembl.orthologs$GeneID)
  }
  ensembl.orthologs$Other_GeneID <- gsub("gene-","",ensembl.orthologs$Other_GeneID)
  ensembl.orthologs$Other_GeneID <- ifelse(ensembl.orthologs$Other_tax_id==39947,
                                       ifelse(startsWith(ensembl.orthologs$Other_GeneID,"OS"),
                                       paste0(substr(ensembl.orthologs$Other_GeneID,1,1),tolower(substr(ensembl.orthologs$Other_GeneID,2,nchar(ensembl.orthologs$Other_GeneID)))),
                                       ensembl.orthologs$Other_GeneID),
                                    ensembl.orthologs$Other_GeneID)
  ensembl.orthologs$Other_GeneID <- ifelse(ensembl.orthologs$Other_tax_id==3694,
                                      gsub("\\.v[0-9].*$","",ensembl.orthologs$Other_GeneID),
                                      ensembl.orthologs$Other_GeneID)
  #Map ids to gene symbols
  ensembl.orthologs <- map.ortho.ids.to.symbol(annotation.data.list,ensembl.orthologs,species.taxid,taxonomy.table,"ENSEMBL")
  #Reshape orthology data with one column for each species
  ensembl.orthologs <- reshape.orthology.data(ensembl.orthologs,species.taxid,taxonomy.table)
  colnames(ensembl.orthologs)[colnames(ensembl.orthologs)!="SYMBOL"] <- paste0(colnames(ensembl.orthologs)[colnames(ensembl.orthologs)!="SYMBOL"]," ENSEMBL")
  return(ensembl.orthologs)
}

process.alliance.orthologs.data <- function(global.alliance.orthologs,species.taxid,taxonomy.table)
{
  #Filter data about the requested species and the species present in the geneslator DB
  alliance.orthologs <- global.alliance.orthologs
  alliance.orthologs$Gene1SpeciesTaxonID <- gsub("NCBITaxon:","",alliance.orthologs$Gene1SpeciesTaxonID)
  alliance.orthologs$Gene2SpeciesTaxonID <- gsub("NCBITaxon:","",alliance.orthologs$Gene2SpeciesTaxonID)
  alliance.orthologs <- alliance.orthologs[alliance.orthologs$Gene1SpeciesTaxonID %in% species.taxid | alliance.orthologs$Gene2SpeciesTaxonID %in% species.taxid,]
  alliance.orthologs.ref <- alliance.orthologs[alliance.orthologs$Gene1SpeciesTaxonID %in% species.taxid,]
  alliance.orthologs.other <- alliance.orthologs[alliance.orthologs$Gene2SpeciesTaxonID %in% species.taxid,]
  alliance.orthologs <- data.frame("Ortho_TAXID"=c(alliance.orthologs.ref$Gene2SpeciesTaxonID,alliance.orthologs.other$Gene1SpeciesTaxonID),
                                   "SYMBOL"=c(alliance.orthologs.ref$Gene1Symbol,alliance.orthologs.other$Gene2Symbol),
                                   "Ortho_SYMBOL"=c(alliance.orthologs.ref$Gene2Symbol,alliance.orthologs.other$Gene1Symbol))
  alliance.orthologs <- unique(alliance.orthologs)
  
  #Reshape orthology data with one column for each species
  alliance.orthologs <- reshape.orthology.data(alliance.orthologs,species.taxid,taxonomy.table)
  colnames(alliance.orthologs)[colnames(alliance.orthologs)!="SYMBOL"] <- paste0(colnames(alliance.orthologs)[colnames(alliance.orthologs)!="SYMBOL"]," ALLIANCE")
 
  return(alliance.orthologs) 
}

process.hcop.data <- function(global.hgnc.orthologs, human.taxid)
{
  #Filter out rows where ids of genes are missing
  global.hgnc.orthologs <- global.hgnc.orthologs[global.hgnc.orthologs$human_entrez_gene!="-" | 
                                                global.hgnc.orthologs$human_ensembl_gene!="-",]
  global.hgnc.orthologs <- global.hgnc.orthologs[global.hgnc.orthologs$ortholog_species_entrez_gene!="-" | 
                                                global.hgnc.orthologs$ortholog_species_ensembl_gene!="-",]
  #Select ref gene ids for human and ortho species
  global.hgnc.orthologs$human_entrez_gene <- ifelse(global.hgnc.orthologs$human_entrez_gene=="-",
    global.hgnc.orthologs$human_ensembl_gene,global.hgnc.orthologs$human_entrez_gene)
  global.hgnc.orthologs$ortholog_species_entrez_gene <- ifelse(global.hgnc.orthologs$ortholog_species_entrez_gene=="-",
    global.hgnc.orthologs$ortholog_species_ensembl_gene,global.hgnc.orthologs$ortholog_species_entrez_gene)
  #Take only relevant columns for the analysis
  global.hgnc.orthologs <- global.hgnc.orthologs[,c("human_entrez_gene","ortholog_species","ortholog_species_entrez_gene")]
  if(nrow(global.hgnc.orthologs)>0){
    global.hgnc.orthologs[["Human_tax_id"]] <- human.taxid
  } else {
    global.hgnc.orthologs[["Human_tax_id"]] <- integer(0)
  }
  colnames(global.hgnc.orthologs) <- c("Human_geneid","Species1_taxid","Species1_geneid","Human_taxid")
  #Get Human-other species orthologs data
  human.hgnc.orthologs <- global.hgnc.orthologs[,c("Human_taxid","Human_geneid","Species1_taxid","Species1_geneid")]
  colnames(human.hgnc.orthologs) <- c("Species1_taxid","Species1_geneid","Species2_taxid","Species2_geneid")
  #Get Other species-other species orthologs data
  other.hgnc.orthologs <- global.hgnc.orthologs
  colnames(other.hgnc.orthologs) <- c("Human_geneid","Species2_taxid","Species2_geneid","Human_taxid")
  other.hgnc.orthologs <- inner_join(global.hgnc.orthologs, other.hgnc.orthologs,
    by = join_by(Human_geneid, Human_taxid, Species1_geneid < Species2_geneid))
  other.hgnc.orthologs <- other.hgnc.orthologs[,c("Species1_taxid","Species1_geneid","Species2_taxid","Species2_geneid")]
  #Remove paralogs
  other.hgnc.orthologs <- other.hgnc.orthologs[other.hgnc.orthologs$Species1_taxid!=other.hgnc.orthologs$Species2_taxid,]
  #Merge human-other and other-other ortohologs data and remove duplicates
  global.hgnc.orthologs <- unique(rbind(human.hgnc.orthologs,other.hgnc.orthologs))
  
  return(global.hgnc.orthologs)
}

process.hgnc.orthologs.data <- function(global.hgnc.orthologs,species.taxid,taxonomy.table,annotation.data.list)
{
  #Filter data about the requested species
  hgnc.orthologs.ref <- global.hgnc.orthologs[global.hgnc.orthologs$Species1_taxid %in% species.taxid,]
  hgnc.orthologs.other <- global.hgnc.orthologs[global.hgnc.orthologs$Species2_taxid %in% species.taxid,]
  hgnc.orthologs <- data.frame("GeneID"=c(hgnc.orthologs.ref$Species1_geneid,hgnc.orthologs.other$Species2_geneid),
                                   "Other_tax_id"=c(hgnc.orthologs.ref$Species2_taxid,hgnc.orthologs.other$Species1_taxid),
                                   "Other_GeneID"=c(hgnc.orthologs.ref$Species2_geneid,hgnc.orthologs.other$Species1_geneid))
  
  #Get species info
  valid.pos <- sapply(taxonomy.table$taxid, function(x) any(x %in% species.taxid))
  species.info <- strsplit(taxonomy.table[valid.pos,"official_name"]," ")[[1]]
  species.name <- taxonomy.table[valid.pos,"species"]
  
  #Map ref species ids to gene symbols
  map.ref.ids.to.symbol <- map.keys.to.values(annotation.data.list[[species.name]],hgnc.orthologs$GeneID,"SYMBOL","ENTREZID")
  hgnc.orthologs <- merge(hgnc.orthologs,map.ref.ids.to.symbol,by.x="GeneID",by.y="ENTREZID",all.x=T)
  colnames(hgnc.orthologs)[colnames(hgnc.orthologs)=="SYMBOL"] <- "SYM_ENTREZ"
  map.ref.ids.to.symbol <- map.keys.to.values(annotation.data.list[[species.name]],hgnc.orthologs$GeneID,"SYMBOL","ENSEMBL")
  hgnc.orthologs <- merge(hgnc.orthologs,map.ref.ids.to.symbol,by.x="GeneID",by.y="ENSEMBL",all.x=T)
  hgnc.orthologs[["Ref_Symbol"]] <- ifelse(is.na(hgnc.orthologs$SYM_ENTREZ),hgnc.orthologs$SYMBOL,hgnc.orthologs$SYM_ENTREZ)
  hgnc.orthologs <- as.data.frame(hgnc.orthologs[!is.na(hgnc.orthologs$Ref_Symbol),c("Other_tax_id","Other_GeneID","Ref_Symbol")])
  
  #Map other species ids to gene symbols
  map.other.ids.to.symbol <- data.frame(ID=character(),SYMBOL=character())
  for(i in 1:nrow(taxonomy.table)) {
    if(all(unlist(taxonomy.table[i,"taxid"])!=species.taxid)){
      list.gene.ids <- hgnc.orthologs[hgnc.orthologs$`Other_tax_id` %in% unlist(taxonomy.table[i,"taxid"]),"Other_GeneID"]
      other.species.info <- strsplit(taxonomy.table[i,"official_name"],"_")[[1]]
      other.species.name <- taxonomy.table[i,"species"]
      res.table.entrez <- map.keys.to.values(annotation.data.list[[other.species.name]],list.gene.ids,"SYMBOL","ENTREZID")
      colnames(res.table.entrez)[colnames(res.table.entrez)=="SYMBOL"] <- "SYM_ENTREZ"
      res.table.ensembl <- map.keys.to.values(annotation.data.list[[other.species.name]],list.gene.ids,"SYMBOL","ENSEMBL")
      res.table <- merge(res.table.entrez,res.table.ensembl,by.x="ENTREZID",by.y="ENSEMBL")
      res.table$SYMBOL <- ifelse(is.na(res.table$SYM_ENTREZ),res.table$SYMBOL,res.table$SYM_ENTREZ)
      res.table <- res.table[,c("ENTREZID","SYMBOL")]
      colnames(res.table) <- c("ID","SYMBOL")
      map.other.ids.to.symbol <- rbind(map.other.ids.to.symbol,res.table)
    }
  }
  hgnc.orthologs <- merge(hgnc.orthologs,map.other.ids.to.symbol,by.x="Other_GeneID",by.y="ID",all.x=T)
  hgnc.orthologs <- hgnc.orthologs[,c("Other_tax_id","Ref_Symbol","SYMBOL")]
  colnames(hgnc.orthologs) <- c("Ortho_TAXID","SYMBOL","Ortho_SYMBOL")
  
  #Reshape orthology data with one column for each species
  hgnc.orthologs <- reshape.orthology.data(hgnc.orthologs,species.taxid,taxonomy.table)
  colnames(hgnc.orthologs)[colnames(hgnc.orthologs)!="SYMBOL"] <- paste0(colnames(hgnc.orthologs)[colnames(hgnc.orthologs)!="SYMBOL"]," HGNC")
  
  return(hgnc.orthologs)
}

reshape.orthology.data <- function(orthologs.data,species.taxid,taxonomy.table)
{
  for(i in 1:nrow(taxonomy.table)) {
    if(all(unlist(taxonomy.table[i,"taxid"])!=species.taxid)){
      orthologs.data[[paste0("ORTHO",toupper(taxonomy.table[i,"species"]))]] <- ifelse(orthologs.data$Ortho_TAXID %in% unlist(taxonomy.table[i,"taxid"]),orthologs.data$Ortho_SYMBOL,NA)
    }
  }
  orthologs.data <- orthologs.data[,!startsWith(colnames(orthologs.data),"Ortho_")]
  orthologs.data <- orthologs.data %>% dplyr::group_by(SYMBOL) %>% dplyr::summarise(across(everything(),function(x){
    unique.info <- unique(unlist(strsplit(as.character(x),"\\|")))
    res <- paste0(sort(unique.info[!is.na(unique.info)]),collapse="|")
    ifelse(res=="",NA,res)
  }))
  return(orthologs.data)
}

process.go.dictionary <- function(go.dictionary)
{
  go.dictionary <- go.dictionary[,c("id","alt_id","name","namespace")]
  go.dictionary$id <- apply(go.dictionary,1,function(row){
    if(row[["alt_id"]]==""){
      return(row[["id"]])
    } else {
      return(paste0(c(row[["id"]],strsplit(row[["alt_id"]],"; ")[[1]]),collapse = "|"))
    }
  })
  go.dictionary <- go.dictionary[,c("id","name","namespace")]
  colnames(go.dictionary) <- c("GO","GONAME","GOTYPE")
  go.dictionary <- go.dictionary[go.dictionary$GOTYPE!="external",]
  go.dictionary[go.dictionary$GOTYPE=="biological_process","GOTYPE"] <- "BP"
  go.dictionary[go.dictionary$GOTYPE=="cellular_component","GOTYPE"] <- "CC"
  go.dictionary[go.dictionary$GOTYPE=="molecular_function","GOTYPE"] <- "MF"
  go.dictionary <- as.data.frame(go.dictionary %>% separate_rows(GO,sep="\\|"))
  return(go.dictionary)
}

process.go.data <- function(go.data,go.dictionary,annotation.data.list,species)
{
  go.data <- go.data[go.data$V1=="UniProtKB",c(2,5,7)]
  colnames(go.data) <- c("UNIPROT","GO","GOEVIDENCE")
  go.data <- unique(go.data)
  go.data <- merge(go.data,go.dictionary)
  go.data <- go.data %>% group_by(UNIPROT) %>% summarise(across(everything(),function(x){
    unique.info <- unlist(strsplit(as.character(x),"\\|"))
    res <- paste0(unique.info[!is.na(unique.info)],collapse="|")
    ifelse(res=="",NA,res)
  }))
  map.ids.to.symbol <- map.keys.to.values(annotation.data.list[[species]],
    go.data$UNIPROT,"SYMBOL","UNIPROT")
  go.data <- merge(go.data,map.ids.to.symbol,all.x=T)
  go.data <- go.data[!is.na(go.data$SYMBOL),]
  go.data <- go.data %>% separate_rows(all_of(c("GO","GOEVIDENCE","GONAME","GOTYPE")),sep="\\|")
  go.data$UNIPROT <- NULL
  go.data <- unique(go.data)
  go.data <- go.data %>% group_by(SYMBOL) %>% summarise(across(everything(),function(x){
    unique.info <- unlist(strsplit(as.character(x),"\\|"))
    res <- paste0(unique.info[!is.na(unique.info)],collapse="|")
    ifelse(res=="",NA,res)
  }))
  return(go.data)
}

process.reactome.data <- function(reactome.data,annotation.data.list,species)
{
  if(length(reactome.data)==0){
    return(data.frame())
  }
  #Process reactome data for NCBI entrez IDs
  reactome.data.ncbi <- reactome.data$ncbi
  reactome.data.ncbi <- reactome.data.ncbi[grep("^[0-9]+$",reactome.data.ncbi$V1),c(1,2,4)]
  reactome.data.ncbi <- unique(reactome.data.ncbi)
  colnames(reactome.data.ncbi) <- c("ENTREZID","REACTOMEPATH NCBI","REACTOMEPATHNAME NCBI")
  reactome.data.ncbi <- reactome.data.ncbi %>% group_by(ENTREZID) %>% summarise(across(everything(),function(x){
    res <- paste0(as.character(x),collapse="|")
    ifelse(res=="",NA,res)
  }))
  map.ids.to.symbol <- map.keys.to.values(annotation.data.list[[species]],reactome.data.ncbi$ENTREZID,"SYMBOL","ENTREZID")
  reactome.data.ncbi <- merge(reactome.data.ncbi,map.ids.to.symbol,all.x=T)
  reactome.data.ncbi <- reactome.data.ncbi[!is.na(reactome.data.ncbi$SYMBOL),c("SYMBOL","REACTOMEPATH NCBI","REACTOMEPATHNAME NCBI")]
  
  #Process reactome data for Ensembl IDs
  reactome.data.ens <- reactome.data$ensembl
  reactome.data.ens <- reactome.data.ens[,c(1,2,4)]
  reactome.data.ens <- unique(reactome.data.ens)
  colnames(reactome.data.ens) <- c("ENSEMBL","REACTOMEPATH ENSEMBL","REACTOMEPATHNAME ENSEMBL")
  if(species=="BlackCottonwood"){
    reactome.data.ens$ENSEMBL <- gsub("\\.v[0-9].*$","",reactome.data.ens$ENSEMBL)
  }
  reactome.data.ens <- reactome.data.ens %>% group_by(ENSEMBL) %>% summarise(across(everything(),function(x){
    res <- paste0(as.character(x),collapse="|")
    ifelse(res=="",NA,res)
  }))
  map.ids.to.symbol <- map.keys.to.values(annotation.data.list[[species]],reactome.data.ens$ENSEMBL,"SYMBOL","ENSEMBL")
  reactome.data.ens <- merge(reactome.data.ens,map.ids.to.symbol,all.x=T)
  reactome.data.ens <- reactome.data.ens[!is.na(reactome.data.ens$SYMBOL),c("SYMBOL","REACTOMEPATH ENSEMBL","REACTOMEPATHNAME ENSEMBL")]
  
  #Merge data
  reactome.data <- merge(reactome.data.ncbi,reactome.data.ens,all=T)
  reactome.data$REACTOMEPATH <- apply(reactome.data,1,function(row){
    if(!is.na(row[["REACTOMEPATH NCBI"]]) && !is.na(row[["REACTOMEPATH ENSEMBL"]])){
      paste0(row[["REACTOMEPATH NCBI"]],"|",row[["REACTOMEPATH ENSEMBL"]])
    } else if(is.na(row[["REACTOMEPATH NCBI"]]) && !is.na(row[["REACTOMEPATH ENSEMBL"]])){
      row[["REACTOMEPATH ENSEMBL"]]
    } else if(is.na(row[["REACTOMEPATH ENSEMBL"]]) && !is.na(row[["REACTOMEPATH NCBI"]])){
      row[["REACTOMEPATH NCBI"]]
    } else {
      NA
    }
  })
  reactome.data$REACTOMEPATHNAME <- apply(reactome.data,1,function(row){
    if(!is.na(row[["REACTOMEPATHNAME NCBI"]]) && !is.na(row[["REACTOMEPATHNAME ENSEMBL"]])){
      paste0(row[["REACTOMEPATHNAME NCBI"]],"|",row[["REACTOMEPATHNAME ENSEMBL"]])
    } else if(is.na(row[["REACTOMEPATHNAME NCBI"]]) && !is.na(row[["REACTOMEPATHNAME ENSEMBL"]])){
      row[["REACTOMEPATHNAME ENSEMBL"]]
    } else if(is.na(row[["REACTOMEPATHNAME ENSEMBL"]]) && !is.na(row[["REACTOMEPATHNAME NCBI"]])){
      row[["REACTOMEPATHNAME NCBI"]]
    } else {
      NA
    }
  })
  reactome.data <- reactome.data[,c("SYMBOL","REACTOMEPATH","REACTOMEPATHNAME")]
  reactome.data <- reactome.data %>% separate_rows(all_of(c("REACTOMEPATH","REACTOMEPATHNAME")),sep="\\|")
  reactome.data <- unique(reactome.data)
  reactome.data <- reactome.data %>% group_by(SYMBOL) %>% summarise(across(everything(),function(x){
    res <- paste0(as.character(x),collapse="|")
    ifelse(res=="",NA,res)
  }))
  reactome.data <- as.data.frame(reactome.data)
  
  return(reactome.data)
}

process.wikipathways.data <- function(wikipathways.data,annotation.data.list,species)
{
  wikipathways.data <- unique(wikipathways.data[,c("gene","wpid","name")])
  colnames(wikipathways.data) <- c("ENTREZID","WIKIPATH","WIKIPATHNAME")
  wikipathways.data <- wikipathways.data %>% group_by(ENTREZID) %>% summarise(across(everything(),function(x){
    res <- paste0(as.character(x),collapse="|")
    ifelse(res=="",NA,res)
  }))
  map.ids.to.symbol <- map.keys.to.values(annotation.data.list[[species]],wikipathways.data$ENTREZID,"SYMBOL","ENTREZID")
  wikipathways.data <- merge(wikipathways.data,map.ids.to.symbol,all.x=T)
  wikipathways.data <- wikipathways.data[!is.na(wikipathways.data$SYMBOL),c("SYMBOL","WIKIPATH","WIKIPATHNAME")]
  return(wikipathways.data)
}
