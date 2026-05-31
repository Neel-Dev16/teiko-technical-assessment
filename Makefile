setup:
	python3 -m pip install -r requirements.txt

pipeline:
	python3 load_data.py
	python3 analyze.py

dashboard:
	streamlit run dashboard.py --server.headless true --browser.gatherUsageStats false
